// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file input_shaper.hpp
 * @brief Designs and runs input shapers, which filter a command so that a flexible mode is left at rest: `design::input_shaper`, `InputShaper`.
 *
 * A shaper splits each move of the command into a few, timed to the mode so that the vibrations they start cancel. It
 * needs no sensor and no estimator, only the mode's frequency and damping: for a gantry, a crane's payload, or a
 * pick-and-place arm. It delays the command by its longest impulse:
 *
 * | Sequence | Impulses | Delay, in damped periods | Robustness to an error in the frequency |
 * | --- | --- | --- | --- |
 * | `design::ZV` | 2 | ½ | least |
 * | `design::ZVD` | 3 | 1 | good |
 * | `design::ZVDD` | 4 | 1½ | best |
 * | `design::EI` | 3 | 1 | better than ZVD's, for a small vibration that is always left |
 */

#include "damp/backend.hpp"
#include "damp/design/detail/binomial.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law_family.hpp"
#include "damp/filters/detail/ring.hpp"
#include "damp/law.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/trajectory/trajectory_types.hpp"

namespace damp::design {

/**
 * @struct FlexibleMode
 * @brief Describes the second-order mode an input shaper leaves at rest.
 */
template<typename T = double>
struct FlexibleMode {
    T frequency{T{0}};     ///< Natural frequency fₙ [Hz] (> 0)
    T damping_ratio{T{0}}; ///< Damping ratio ζ ∈ [0, 1): 0, left out, is an undamped mode
};

/** @brief Shapes with 2 impulses, the shortest sequence that leaves the mode at rest: half a damped period long, and the least robust to an error in the frequency. */
struct ZV {
    static constexpr size_t impulses = 2; ///< Impulses of the sequence
};

/** @brief Shapes with 3 impulses over one damped period, so the residual vibration's derivative in the frequency is zero too. */
struct ZVD {
    static constexpr size_t impulses = 3; ///< Impulses of the sequence
};

/** @brief Shapes with 4 impulses over a period and a half, so two derivatives of the residual vibration are zero: the most robust to the frequency, and the longest. */
struct ZVDD {
    static constexpr size_t impulses = 4; ///< Impulses of the sequence
};

/** @brief Shapes with 3 impulses over one damped period, and lets a small vibration through at the mode's frequency for a wider band around it. */
template<typename T = double>
struct EI {
    static constexpr size_t impulses = 3;    ///< Impulses of the sequence
    T                       tolerance{T{0}}; ///< Residual vibration let through, as a fraction of the unshaped one: 0 < V < 1, and given (0.05 is usual)
};

namespace detail {

/** @brief Whether @p S is an EI of some scalar. */
template<typename S>
inline constexpr bool is_ei = false;
template<typename T>
inline constexpr bool is_ei<EI<T>> = true;

/** @brief A spec design::input_shaper takes: ZV, ZVD, ZVDD, or EI. */
template<typename S>
concept ShaperSpec = damp::is_same_v<S, ZV> || damp::is_same_v<S, ZVD> || damp::is_same_v<S, ZVDD> || is_ei<S>;

} // namespace detail

/**
 * @brief Holds an input shaper's impulses, their amplitudes and delays.
 * @tparam T Scalar type
 */
template<typename T = double>
struct [[nodiscard]] InputShaperResult {

    static constexpr size_t kMaxImpulses = 4; ///< Impulses of the longest sequence, ZVDD

    damp::array<T, kMaxImpulses>      amplitudes{}; ///< Impulse amplitudes (sum to 1)
    damp::array<T, kMaxImpulses>      times{};      ///< Impulse times [s]
    damp::array<size_t, kMaxImpulses> delays{};     ///< Sample delays = round(times/Ts)

    size_t       count{0};                            ///< Number of active impulses
    T            Ts{T{0}};                            ///< Command sample time [s]
    bool         success{false};                      ///< status == DesignStatus::ok
    DesignStatus status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief Returns true when the design succeeded. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the longest delay in samples, the latency the shaper adds. */
    [[nodiscard]] constexpr size_t max_delay() const { return (count == 0) ? 0 : delays[count - 1]; }

    /** @brief Converts the design to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr InputShaperResult<damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Designs the shaper for one mode, sampled at Ts.
 *
 * Designs an input shaper, a feedforward filter on a command that leaves a lightly damped mode, such as a
 * swinging payload or a flexible gantry, at rest at the end of a move.
 *
 * @code
 * constexpr auto kShaper = design::input_shaper({.frequency = 2.0, .damping_ratio = 0.05}, kTs, design::ZVD{});
 * static constinit Law<kShaper, float> shaper;
 *
 * shaper.reset(position);                   // once: a shaper of an absolute position starts there
 * const float command = shaper.step(target); // each tick
 * @endcode
 *
 * The shaped command reaches a constant target exactly. Each impulse falls on the nearest sample.
 *
 * @tparam T      Scalar type
 * @param mode    The mode: its natural frequency [Hz] and its damping ratio
 * @param Ts      Sample time of the command [s], at most half a period of the mode
 * @param shaper  The sequence: `ZV{}`, `ZVD{}`, `ZVDD{}`, or `EI{.tolerance = V}`
 * @return The design, an @ref InputShaperResult with amplitudes that sum to 1 and delays in whole samples.
 *
 * @par Errors
 * - `invalid_sample_time`: a Ts that is not positive and finite.
 * - `invalid_parameter`: a frequency, a damping ratio, or a tolerance outside its range, or a half period under one sample.
 *
 * @par Algorithm
 * The impulses are half a damped period @f$ \pi/(\omega_n\sqrt{1-\zeta^2}) @f$ apart. With
 * @f$ K = e^{-\zeta\pi/\sqrt{1-\zeta^2}} @f$, the amplitudes of ZV, ZVD, and ZVDD go as the coefficients of
 * @f$ (1 + Kz)^n @f$ for n = 1, 2, and 3, exact at any damping. EI's are the undamped closed form, exact at
 * @f$ \zeta = 0 @f$ and close for light damping.
 *
 * @see "Preshaping Command Inputs to Reduce System Vibration" (Singer & Seering, 1990), https://doi.org/10.1115/1.2894142
 * @see "Residual Vibration Reduction Using Vector Diagrams to Generate Shaped Inputs" (Singhose, Seering & Singer, 1994), https://doi.org/10.1115/1.2919428
 */
template<typename T = double, detail::ShaperSpec Shaper>
[[nodiscard]] constexpr InputShaperResult<T> input_shaper(const FlexibleMode<T>& mode, T Ts, const Shaper& shaper) {
    static_assert(Shaper::impulses <= InputShaperResult<T>::kMaxImpulses);
    InputShaperResult<T> result{};
    const T              damping = mode.damping_ratio;
    const bool           in_domain = damp::finite_positive(mode.frequency) && damp::finite_non_negative(damping) && (damping < T{1});
    const DesignStatus   inputs = detail::checked_status(damp::finite_positive(Ts), in_domain);
    if (inputs != DesignStatus::ok) {
        return detail::refused<InputShaperResult<T>>(inputs);
    }

    const T wn = T{2} * damp::numbers::pi_v<T> * mode.frequency;
    const T root = damp::sqrt(T{1} - (damping * damping));
    const T wd = wn * root;
    const T half_period = damp::numbers::pi_v<T> / wd; // Td/2

    // Under one sample the impulses fall on the same one; past 2³¹ a delay no longer fits a 32-bit size_t.
    const T half_period_samples = half_period / Ts;
    if (!damp::isfinite(half_period_samples) || half_period_samples < T{1} || half_period_samples * T{3} > T{2147483648.0}) {
        return detail::refused<InputShaperResult<T>>(DesignStatus::invalid_parameter);
    }

    result.count = Shaper::impulses;
    if constexpr (detail::is_ei<Shaper>) {
        const T V = static_cast<T>(shaper.tolerance);
        if (!damp::finite_positive(V) || !(V < T{1})) {
            return detail::refused<InputShaperResult<T>>(DesignStatus::invalid_parameter);
        }
        result.amplitudes = {(T{1} + V) / T{4}, (T{1} - V) / T{2}, (T{1} + V) / T{4}, T{0}};
    } else { // the n impulses of (1 + K·z⁻¹)ⁿ⁻¹
        const T K = damp::exp(-damping * damp::numbers::pi_v<T> / root);
        T       power{1};
        for (size_t i = 0; i < result.count; ++i) {
            result.amplitudes[i] = detail::binomial<T>(result.count - 1, i) * power;
            power *= K;
        }
    }
    for (size_t i = 0; i < result.count; ++i) {
        result.times[i] = static_cast<T>(i) * half_period;
    }

    // Normalize amplitudes to unity DC gain and compute integer sample delays.
    T sum = T{0};
    for (size_t i = 0; i < result.count; ++i) {
        sum += result.amplitudes[i];
    }
    for (size_t i = 0; i < result.count; ++i) {
        result.amplitudes[i] /= sum;
        result.delays[i] = static_cast<size_t>((result.times[i] / Ts) + static_cast<T>(0.5));
    }
    result.Ts = Ts;
    detail::set_status(result, DesignStatus::ok);
    return result;
}

} // namespace damp::design

namespace damp::detail {

/** @brief An InputShaper's impulses: the members it holds, or the constants of a `constexpr` design's Law<kRes, T>. None, in a shaper without a design. */
template<typename T>
struct ShaperSet {
    size_t                 count{0};     ///< Impulses in use
    damp::array<T, 4>      amplitudes{}; ///< Their amplitudes
    damp::array<size_t, 4> delays{};     ///< Their delays in samples, the last the longest
};

/** @brief The impulses of the design @p r: nullopt for a failed one, or one whose longest delay is past @p max_delay. */
template<typename T>
[[nodiscard]] constexpr damp::optional<ShaperSet<T>> shaper_set(const design::InputShaperResult<T>& r, size_t max_delay) {
    if (!r.success || r.max_delay() > max_delay) {
        return damp::nullopt;
    }
    return ShaperSet<T>{.count = r.count, .amplitudes = r.amplitudes, .delays = r.delays};
}

} // namespace damp::detail

namespace damp::trajectory {

namespace detail {
using ::damp::detail::gain_store_t; ///< The core's choice of a runtime's gain store, named once in the trajectory pack
using ::damp::detail::ring_back;    ///< The core's ring index, named once in the trajectory pack
using ::damp::detail::ring_next;    ///< The same
using ::damp::detail::shaper_set;   ///< A design's impulses, checked: its Law's family reads them too
using ::damp::detail::ShaperSet;    ///< The set they are
} // namespace detail

/**
 * @ingroup trajectory
 * @brief Shapes a command stream so that a flexible mode is left at rest.
 *
 * `step(command)` returns the shaped command each tick. The Law of a `constexpr` design sizes its delay line
 * from the design's longest delay:
 * @code
 * static constexpr auto kShaper = design::input_shaper({.frequency = 2.0, .damping_ratio = 0.05}, kTs, design::ZVD{});
 * static constinit Law<kShaper, float> shaper;
 * @endcode
 * A design made at start-up, or a mode that moves, names the longest delay it may have:
 * `InputShaper<800, float> shaper{res.as<float>()};`. A design past that is refused, and the shaper then passes
 * the command through.
 *
 * @tparam MaxDelay Maximum impulse delay in samples the buffer can hold
 * @tparam T        Scalar type (float or double)
 * @tparam Gains    Where the impulses live: void, the default, for members, or the constants of a
 *                  `constexpr` design's Law<kRes, T> (detail::ConstantGainSet)
 */
template<size_t MaxDelay, typename T = float, typename Gains = void>
class InputShaper {
    using Store = detail::gain_store_t<Gains, detail::ShaperSet<T>>; ///< The impulses' storage
    static constexpr bool kHeld = !Store::constant;                  ///< They are members: set_gains changes them

public:
    static constexpr size_t kBufferLength = MaxDelay + 1; ///< Samples of the delay line

    /** @brief Constructs a shaper with no design, which passes the command through. */
    constexpr InputShaper() = default;

    /**
     * @brief Constructs a shaper from its design, its delay line at 0 (see reset()).
     *
     * Under constant evaluation a failed design, or one whose longest delay exceeds
     * MaxDelay, does not compile; at run time either leaves the shaper a pass-through.
     */
    constexpr explicit InputShaper(const design::InputShaperResult<T>& design) {
        if constexpr (kHeld) {
            if (detail::design_runs(design.success, design.status)) {
                // invalid_parameter: the buffer cannot hold the longest delay, raise MaxDelay
                (void)detail::design_runs(set_gains(design), ::damp::design::DesignStatus::invalid_parameter);
            }
        } else {
            (void)detail::design_runs(design.success, design.status);
        }
    }

    /**
     * @brief Replaces the design, for a mode that moved (a payload picked up), and keeps the delay line.
     *
     * Refused (false, nothing changed) for a failed design or one whose longest delay exceeds MaxDelay.
     */
    [[nodiscard]] constexpr bool set_gains(const design::InputShaperResult<T>& design)
        requires kHeld
    {
        const auto set = detail::shaper_set(design, MaxDelay);
        if (!set) {
            return false;
        }
        k_.set = *set;
        return true;
    }

    /** @brief Shapes one sample of the command. */
    constexpr T step(T command) {
        if (!valid()) {
            return command;
        }
        buffer_[head_] = command;
        T out{0};
        for (size_t i = 0; i < k_->count; ++i) {
            out += k_->amplitudes[i] * buffer_[detail::ring_back(head_, k_->delays[i], MaxDelay)];
        }
        head_ = detail::ring_next(head_, MaxDelay);
        return out;
    }

    /** @brief Returns true when a design is installed: a shaper without one passes the command through. */
    [[nodiscard]] constexpr bool valid() const { return k_->count > 0; }

    /**
     * @brief Fills the delay line with a command, so that it passes unchanged from the next sample.
     *
     * Seed an absolute position stream with the current position; the default 0 suits
     * an incremental (velocity, delta) stream.
     */
    constexpr void reset(T command = T{0}) {
        for (T& v : buffer_) {
            v = command;
        }
        head_ = 0;
    }

private:
    damp::array<T, kBufferLength> buffer_{}; ///< The delay line, a ring
    size_t                        head_{0};  ///< Its next slot
    [[no_unique_address]] Store   k_{};      ///< The impulses: members, or no storage on a `constexpr` design's Law<kRes, T>
};

} // namespace damp::trajectory

namespace damp::detail {

/** @brief The longest delay of an input shaper's Law: the design's. One made at start-up has none to give the type, and does not compile. */
template<const auto& Res>
[[nodiscard]] consteval size_t shaper_capacity() {
    if constexpr (constant_design<Res>) {
        return Res.max_delay();
    } else {
        static_assert(
            constant_design<Res>,
            "Law<kRes, T> sizes an input shaper's delay line from a constexpr design. One made at start-up names the longest delay it may have: "
            "trajectory::InputShaper<MaxDelay, T> shaper{kRes.as<T>()};"
        );
        return 0;
    }
}

/** @brief An input shaper's design deploys as InputShaper, its delay line as long as the design's longest delay. */
template<typename U>
struct law_family<design::InputShaperResult<U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = trajectory::InputShaper<shaper_capacity<Res>(), T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() { return shaper_set(damp::as<T>(Res), Res.max_delay()); }
};

} // namespace damp::detail
