// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file fir.hpp
 * @brief Designs FIR filters by the window method and runs them: design::fir, FirFilter, and the adaptive
 *        NlmsFilter.
 */


#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/law.hpp"
#include "damp/filters/detail/fir_design.hpp"
#include "damp/filters/detail/ring.hpp"
#include "damp/filters/fir_types.hpp" // IWYU pragma: export
#include "damp/law.hpp"               // IWYU pragma: export
#include "damp/math/math.hpp"

namespace damp {
namespace design {

/**
 * @brief Designs a low-pass or a high-pass FIR from its cutoff.
 *
 * Designs a FIR filter with linear phase by the window method. It delays every frequency by the same
 * (N − 1)/2 samples, N being the number of taps, so a signal in the passband keeps its shape.
 *
 * This form designs a low-pass, the default, or a high-pass. The gain is exactly 1 at DC for a low-pass
 * and at Nyquist for a high-pass. A high-pass needs an odd number of taps: an even number becomes the
 * next odd one, or the one below where `MaxTaps` leaves no room. `n_taps` in the result says how many it
 * has.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kFir = design::fir<64>({.taps = 31, .cutoff = 100.0}, kTs); // 100 Hz low-pass at 1 kHz
 * static constinit Law<kFir, float> fir; // each tick: y = fir.step(x);
 * @endcode
 *
 * The result's `to_state_space()` is the filter as a discrete model, for its frequency response on the
 * host: `analysis::bode(kFir.to_state_space(), omega)`.
 *
 * @tparam MaxTaps The most taps the result can hold. `Law<kRes, T>` stores only the taps of the design.
 * @tparam T       Scalar type, deduced from Ts.
 * @param spec     The number of taps, the cutoff [Hz], Lowpass or Highpass, and the window.
 * @param Ts       The sample time [s], finite and positive.
 * @return The taps, their number, and the sample time (@ref FirResult).
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: the number of taps is not 1 to `MaxTaps`, the cutoff is not inside (0, Nyquist),
 *   or the type is Bandpass or Bandstop.
 * - `singular`: the gain the taps are scaled by is 0 to rounding, as for a high-pass of one tap.
 *
 * @par Algorithm
 * The taps are the impulse response of the ideal low-pass, truncated to @f$N@f$ taps and multiplied by the
 * window @f$w[n]@f$:
 * @f[
 *   h[n] = w[n]\,\frac{\sin\left(2 \pi f_c T_s\,(n - \alpha)\right)}{\pi\,(n - \alpha)},\qquad \alpha = \frac{N - 1}{2}.
 * @f]
 * A high-pass is @f$\delta[n - \alpha] - h[n]@f$, which needs @f$\alpha@f$ to be a whole number. A band-pass is
 * the difference of two low-passes, and a band-stop is @f$\delta[n - \alpha]@f$ less that band-pass.
 *
 * @note Compare with MATLAB®'s `fir1(N - 1, 2 * fc * Ts)`. `matlab::fir1` takes the order and Wn as MATLAB®
 *       does.
 * @see "Discrete-Time Signal Processing" (Oppenheim & Schafer), FIR window method
 */
template<size_t MaxTaps, typename T = double>
constexpr FirResult<MaxTaps, T> fir(const FirSpec<T>& spec, T Ts) {
    if (!damp::finite_positive(Ts)) {
        return detail::refused<FirResult<MaxTaps, T>>(DesignStatus::invalid_sample_time);
    }
    return detail::fir_cycles<MaxTaps, T>(spec.taps, spec.cutoff * Ts, spec.type, spec.window, Ts);
}

/** @brief Refuses a call without `Ts`. */
template<size_t MaxTaps, typename T = double>
constexpr auto fir(const FirSpec<T>& spec) {
    detail::refuse_without_ts<T>();
    return fir<MaxTaps>(spec, T{0});
}

/**
 * @brief Designs a band-pass or a band-stop FIR from the two edges of its band.
 *
 * The gain is exactly 1 at the middle of the band for a band-pass and at DC for a band-stop. A band-stop
 * needs an odd number of taps, as a high-pass does.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kBand = design::fir<64>(design::FirBandSpec{.taps = 51, .lower = 50.0, .upper = 150.0}, kTs);
 * static constinit Law<kBand, float> band; // each tick: y = band.step(x);
 * @endcode
 *
 * @tparam MaxTaps The most taps the result can hold. `Law<kRes, T>` stores only the taps of the design.
 * @tparam T       Scalar type, deduced from Ts.
 * @param spec     The number of taps, the edges of the band [Hz], Bandpass or Bandstop, and the window.
 * @param Ts       The sample time [s], finite and positive.
 * @return The taps, their number, and the sample time (@ref FirResult).
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: the number of taps is not 1 to `MaxTaps`, an edge is not inside (0, Nyquist), the
 *   lower edge is not below the upper one, or the type is Lowpass or Highpass.
 * - `singular`: the gain the taps are scaled by is 0 to rounding.
 */
template<size_t MaxTaps, typename T = double>
constexpr FirResult<MaxTaps, T> fir(const FirBandSpec<T>& spec, T Ts) {
    if (!damp::finite_positive(Ts)) {
        return detail::refused<FirResult<MaxTaps, T>>(DesignStatus::invalid_sample_time);
    }
    return detail::fir_cycles<MaxTaps, T>(spec.taps, spec.lower * Ts, spec.upper * Ts, spec.type, spec.window, Ts);
}

/** @brief Refuses a call without `Ts`. */
template<size_t MaxTaps, typename T = double>
constexpr auto fir(const FirBandSpec<T>& spec) {
    detail::refuse_without_ts<T>();
    return fir<MaxTaps>(spec, T{0});
}

} // namespace design

namespace detail {

/**
 * @brief Σₖ b[k]·x[newest − k] for k = 0 … n − 1, x a ring of n samples whose newest is at @p newest
 *
 * Two contiguous stretches of the ring, newest first: x[newest] down to x[0], then x[n − 1] down
 * to x[newest + 1], with k carrying on across both. The sum is in the order of one pass around the
 * ring, with no wrap test and no division per tap.
 */
template<size_t N, typename T>
[[nodiscard]] constexpr T fir_dot(const damp::array<T, N>& b, const damp::array<T, N>& x, size_t newest, size_t n) {
    T      y = T{0};
    size_t k = 0;
    for (size_t j = newest + 1; j-- > 0; ++k) {
        y += b[k] * x[j];
    }
    for (size_t j = n; j-- > newest + 1; ++k) {
        y += b[k] * x[j];
    }
    return y;
}

} // namespace detail

namespace detail {

/** @brief A FirFilter's taps and its period: the members it holds, or the constants of a `constexpr` design's Law<kRes, T>. */
template<size_t MaxTaps, typename T, Checked C = Checked::at_run_time>
struct FirSet {
    static constexpr Checked checked = C; ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true

    size_t n_taps{1}; ///< How many are in force
    T      Ts{};      ///< [s] The sample time
    // b last in the set, and the set last in the filter: with a member after the taps g++ keeps a
    // counter in the tick's first loop, one more instruction a tap (checks/codegen/fir.cpp)
    damp::array<T, MaxTaps> b{}; ///< The taps, b[0] on the newest sample
};

/** @brief The taps of the design @p r in the scalar @p T, in storage for @p Capacity of them: nullopt for a failed one, one longer than that, a tap that is not finite, or a Ts that is not finite and positive. */
template<size_t Capacity, typename T, Checked C = Checked::at_run_time, size_t MaxTaps, typename U>
[[nodiscard]] constexpr damp::optional<FirSet<Capacity, T, C>> fir_set(const design::FirResult<MaxTaps, U>& r) {
    if (!r.success || r.n_taps < 1 || r.n_taps > Capacity || r.n_taps > MaxTaps) {
        return damp::nullopt;
    }
    FirSet<Capacity, T, C> set{.n_taps = r.n_taps, .Ts = static_cast<T>(r.Ts)};
    if (!damp::finite_positive(set.Ts)) {
        return damp::nullopt;
    }
    for (size_t i = 0; i < r.n_taps; ++i) {
        set.b[i] = static_cast<T>(r.b[i]);
        if (!damp::isfinite(set.b[i])) {
            return damp::nullopt;
        }
    }
    return set;
}

} // namespace detail

/**
 * @brief Runs a FIR filter, such as a low-pass with linear phase.
 *
 * Call `step(x)` once per sample period. `design::fir` designs the taps. To run taps of your own, fill a
 * `FirResult`.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kFir = design::fir<64>({.taps = 31, .cutoff = 100.0}, kTs);
 *
 * static constinit Law<kFir, float> fir; // the taps are constants of the type, the delay line 31 samples
 * float y = fir.step(x);                 // once per sample
 *
 * static constinit FirFilter<64, float> tunable{kFir}; // the taps are members, which set_gains changes
 * @endcode
 *
 * The delay line starts at 0, as if the input had been 0 before the first sample. A design that failed
 * does not compile where the filter is constant-evaluated, as above. At run time the filter outputs 0 and
 * valid() is false.
 *
 * @note The tick does not test its input. A sample that is not finite makes the output NaN until it has
 *       left the delay line, n_taps() samples later, or until reset(). Check the readings before the
 *       filter, with damp::isfinite.
 *
 * @par Algorithm
 * The output is the dot product of the taps and the last @f$N@f$ samples:
 * @f[
 *   y[n] = \sum_{k=0}^{N-1} b[k]\,x[n-k].
 * @f]
 *
 * @tparam MaxTaps The most taps it can run, and the length of its delay line.
 * @tparam T       Scalar type, float or double.
 * @tparam Gains   Where the taps live. Leave it out for members. `Law<kRes, T>` sets it to the constants of
 *                 its design.
 */
template<size_t MaxTaps, typename T = float, typename Gains = void>
class FirFilter {
    using Store = detail::gain_store_t<Gains, detail::FirSet<MaxTaps, T>>; ///< The taps' storage
    static constexpr bool kHeld = !Store::constant;                        ///< They are members: set_gains changes them

public:
    static_assert(MaxTaps >= 1, "FirFilter needs MaxTaps >= 1");

    /** @brief Constructs a filter with no design: it outputs 0 and is not valid() until set_gains installs one. */
    constexpr FirFilter() = default;

    /**
     * @brief Constructs the filter from its design, in any scalar and of any capacity whose taps fit.
     *
     * A design that set_gains would refuse does not compile when constant-evaluated. At run time the filter
     * outputs 0 and is not valid().
     */
    template<size_t M, typename U>
    constexpr FirFilter(const design::FirResult<M, U>& result) { // NOLINT(google-explicit-constructor): assign-from-design
        if constexpr (kHeld) {
            static_cast<void>(detail::design_runs(result.success, result.status, set_gains(result)));
        } else {
            static_cast<void>(detail::design_runs(result.success, result.status));
        }
    }

    /** @brief Returns true when the filter runs a design, false when default-constructed or built from a design it refused. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /**
     * @brief Returns the taps in force and their sample time, as set_gains takes them.
     *
     * Its `success` is false while the filter is not valid().
     */
    constexpr design::FirResult<MaxTaps, T> gains() const {
        design::FirResult<MaxTaps, T> out{.b = k_->b, .n_taps = k_->n_taps, .Ts = k_->Ts};
        return detail::set_status(out, valid_ ? design::DesignStatus::ok : design::DesignStatus::invalid_parameter);
    }

    /** @brief Returns the sample time its design was made for [s]. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

    /**
     * @brief Installs the taps of another design, in any scalar.
     *
     * A design with the same number of taps keeps the delay line. Another number clears it.
     *
     * @param result The design to install.
     * @return True when it is installed. False, with nothing changed, for a failed design, one with more taps
     *         than MaxTaps, a tap that is not finite, or a Ts that is not finite and positive.
     */
    template<size_t M, typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::FirResult<M, U>& result) {
        const auto set = detail::fir_set<MaxTaps, T, Store::Set::checked>(result);
        if (!set) {
            return false;
        }
        const bool same_length = set->n_taps == k_->n_taps;
        k_.set = *set;
        valid_ = true;
        if (!same_length) {
            reset();
        }
        return true;
    }

    /** @brief Filters one sample and returns the output. */
    constexpr T step(T x) {
        if constexpr (MaxTaps == 1) {
            return k_->b[0] * x; // a gain reads no past sample
        } else {
            x_[write_] = x;
            const T y = detail::fir_dot(k_->b, x_, write_, k_->n_taps);
            write_ = detail::ring_next(write_, k_->n_taps - 1);
            return y;
        }
    }

    /** @brief Clears the delay line and keeps the taps. */
    constexpr void reset() {
        x_ = {};
        write_ = 0;
    }

    /**
     * @brief Fills the delay line with @p x, so that the filter starts at rest on it: a step(x) gives @p x times the sum of the taps, with no transient.
     *
     * @return True when it restarted. False, with nothing changed, for a value that is not finite.
     */
    [[nodiscard]] constexpr bool reset(T x) {
        if (!damp::isfinite(x)) {
            return false;
        }
        for (T& held : x_) {
            held = x;
        }
        write_ = 0;
        return true;
    }

    /** @brief Returns the number of taps in force. */
    [[nodiscard]] constexpr size_t n_taps() const { return k_->n_taps; }

    /** @brief Returns the tap b[k], or 0 for a k past the last one. */
    [[nodiscard]] constexpr T coefficient(size_t k) const {
        return (k < k_->n_taps) ? k_->b[k] : T{0};
    }

private:
    damp::array<T, MaxTaps> x_{}; ///< The delay line, a ring

    /** @brief It runs a design; always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false};
    size_t                                                      write_{0}; ///< Its next slot
    [[no_unique_address]] Store                                 k_{};      ///< The taps: members, or no storage on a `constexpr` design's Law<kRes, T>

    // ---- the library's internals --------------------------------------------------------

    friend struct detail::Access; // a composite moves the point its input is taken about

    /** @brief Take the input, from the next tick on, as though it had always been @p dx higher: every sample in the delay line moves by dx. */
    constexpr void shift_inputs(T dx) {
        for (T& held : x_) {
            held += dx;
        }
    }
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<size_t MaxTaps, typename T>
FirFilter(const design::FirResult<MaxTaps, T>&) -> FirFilter<MaxTaps, T>;

namespace design {

/**
 * @struct NlmsSpec
 * @brief Sets the length and the adaptation rate of an NlmsFilter.
 *
 * A larger step size μ adapts faster and follows more noise, and 0 holds the weights.
 */
template<typename T = double>
struct NlmsSpec {
    size_t                   taps{0};                        ///< The number of weights, 1 to MaxTaps
    T                        step_size{static_cast<T>(0.5)}; ///< The step size μ, ≥ 0 and below 2 for stability, which set_gains does not check; left out, 0.5
    damp::type_identity_t<T> regularization{};               ///< ε, ≥ 0, in the input's units squared. It limits the step on a small input; left out, 0
};

} // namespace design

/**
 * @brief Runs a FIR filter that learns its weights from a desired signal (normalized LMS).
 *
 * Call `step(x, d)` once per sample period with the input x and the desired output d. The filter adapts its
 * weights so that its output follows d. Use it to identify the impulse response of a system (x is its
 * input, d its output), or to cancel interference (x is a reference for the interference, d the signal
 * that contains it, and last_error() the signal without it).
 *
 * There is no design. The filter starts with MaxTaps weights, all 0, and a step size of 0.5, which
 * set_gains changes. A larger step size adapts faster and follows more noise. Keep it below 2 for
 * stability, which set_gains does not check. `coefficients(Ts)` returns the weights as a design, which a
 * `FirFilter` runs without adapting.
 *
 * @code
 * NlmsFilter<32> canceller;
 * if (!canceller.set_gains({.taps = 16, .step_size = 0.1f, .regularization = 1e-6f})) { } // refused: nothing changed
 *
 * static_cast<void>(canceller.step(reference, measured)); // once per sample
 * float clean = canceller.last_error();
 * @endcode
 *
 * `set_gains` takes a `design::NlmsSpec`: `.taps`, the number of weights; `.step_size`, μ; and
 * `.regularization`, ε, in the input's units squared, which limits the step while the input is small.
 * With the default ε of 0 the adaptation does not depend on the scale of the input. A tick whose last
 * samples are all 0 leaves the weights as they are.
 *
 * @note The tick does not test its inputs. An x or a d that is not finite can make every weight NaN, until
 *       reset(). Check the readings before the filter, with damp::isfinite.
 *
 * @par Algorithm
 * Each tick computes the output and its error, then moves the weights along the input:
 * @f[
 *   y[n] = \mathbf{b}^\top \mathbf{x},\qquad e[n] = d[n] - y[n],\qquad
 *   \mathbf{b} \leftarrow \mathbf{b} + \frac{\mu\,e[n]}{\varepsilon + \|\mathbf{x}\|^2}\,\mathbf{x},
 * @f]
 * where @f$\mathbf{x}@f$ holds the last samples of the input, the newest first.
 *
 * @see "Adaptive Filter Theory" (Haykin), NLMS algorithm
 *
 * @tparam MaxTaps The most weights it can have.
 * @tparam T       Scalar type, float or double.
 */
template<size_t MaxTaps, typename T = float>
class NlmsFilter {
public:
    static_assert(MaxTaps >= 1, "NlmsFilter needs MaxTaps >= 1");

    /** @brief Constructs a filter with MaxTaps weights, all 0, and a step size of 0.5. */
    constexpr NlmsFilter() = default;

    /** @brief Returns the length, the step size, and the regularization in force. */
    [[nodiscard]] constexpr design::NlmsSpec<T> gains() const { return gains_; }

    /**
     * @brief Sets the length, the step size, and the regularization.
     *
     * The same length keeps the weights and the delay line. Another length clears them.
     *
     * @param spec The settings (`design::NlmsSpec`).
     * @return True when they are set. False, with nothing changed, for a length that is not 1 to MaxTaps, or a
     *         step size or a regularization that is negative or not finite.
     */
    [[nodiscard]] constexpr bool set_gains(const design::NlmsSpec<T>& spec) {
        if (spec.taps < 1 || spec.taps > MaxTaps || !damp::finite_non_negative(spec.step_size) || !damp::finite_non_negative(spec.regularization)) {
            return false;
        }
        const bool same_length = spec.taps == gains_.taps;
        gains_ = spec;
        if (!same_length) {
            reset();
        }
        return true;
    }

    /**
     * @brief Filters one sample, then adapts the weights toward the desired output.
     *
     * @param x The input sample.
     * @param d The desired output for this sample.
     * @return The output, from the weights before they adapt.
     */
    constexpr T step(T x, T d) {
        x_[write_] = x;

        // y = b · x and ‖x‖², newest first in the ring's two stretches (as FirFilter's detail::fir_dot)
        T      y = T{0};
        T      power = T{0};
        size_t k = 0;
        for (size_t j = write_ + 1; j-- > 0; ++k) {
            y += b_[k] * x_[j];
            power += x_[j] * x_[j];
        }
        for (size_t j = gains_.taps; j-- > write_ + 1; ++k) {
            y += b_[k] * x_[j];
            power += x_[j] * x_[j];
        }

        const T e = d - y;
        const T denom = gains_.regularization + power;
        if (denom > T{0}) {
            const T step = (gains_.step_size * e) / denom;
            k = 0;
            for (size_t j = write_ + 1; j-- > 0; ++k) {
                b_[k] += step * x_[j];
            }
            for (size_t j = gains_.taps; j-- > write_ + 1; ++k) {
                b_[k] += step * x_[j];
            }
        }

        write_ = detail::ring_next(write_, gains_.taps - 1);
        last_error_ = e;
        return y;
    }

    /** @brief Clears the weights, the delay line, and the last error, and keeps the settings. */
    constexpr void reset() {
        b_ = {};
        x_ = {};
        write_ = 0;
        last_error_ = T{0};
    }

    /** @brief Returns the number of weights in force. */
    [[nodiscard]] constexpr size_t n_taps() const { return gains_.taps; }
    /** @brief Returns the error of the last tick, the desired output less the output. */
    [[nodiscard]] constexpr T last_error() const { return last_error_; }
    /** @brief Returns the weight of the sample k ticks ago, or 0 for a k past the last one. */
    [[nodiscard]] constexpr T coefficient(size_t k) const {
        return (k < gains_.taps) ? b_[k] : T{0};
    }

    /**
     * @brief Returns the weights as a design that a FirFilter runs.
     *
     * @param Ts The sample time of the design [s], which the adaptation does not need.
     * @return The weights as they are now (`design::FirResult`).
     */
    constexpr design::FirResult<MaxTaps, T> coefficients(T Ts) const {
        design::FirResult<MaxTaps, T> out{.n_taps = gains_.taps, .Ts = Ts};
        for (size_t i = 0; i < gains_.taps; ++i) {
            out.b[i] = b_[i];
        }
        return detail::set_status(out, design::DesignStatus::ok);
    }

private:
    damp::array<T, MaxTaps> b_{};
    damp::array<T, MaxTaps> x_{};
    design::NlmsSpec<T>     gains_{.taps = MaxTaps}; ///< The length, μ, and ε
    size_t                  write_{0};
    T                       last_error_{T{0}};
};

namespace detail {

/** @brief A FIR design deploys as FirFilter. On the Law and ::Tunable the delay line is the design's taps, no longer; ::Dense has its MaxTaps. */
template<size_t MaxTaps, typename U>
struct law_family<design::FirResult<MaxTaps, U>> : gain_set_family {
    /** @brief The delay line's length: the design's own taps on its structure, its capacity on members. */
    template<const auto& Res, typename Gains>
    [[nodiscard]] static consteval size_t capacity() {
        if constexpr (damp::is_same_v<Gains, void>) {
            return MaxTaps;
        } else {
            return damp::max(size_t{1}, Res.n_taps);
        }
    }
    template<const auto& Res, typename T, typename Gains>
    using runtime = FirFilter<capacity<Res, Gains>(), T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() { return fir_set<damp::max(size_t{1}, Res.n_taps), T, Checked::where_declared>(Res); }
};

} // namespace detail

} // namespace damp
