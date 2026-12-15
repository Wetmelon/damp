// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file impulse.hpp
 * @brief Impulse excitation — design payload and runtime generator
 */


#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/systems/detail/delay_split.hpp" // nearest_samples

namespace damp {
namespace design {

/**
 * @struct ImpulseConfig
 * @brief Configuration for a one-shot rectangular impulse (Dirac stand-in).
 *
 * Emits `amplitude` for `width_s` seconds, rounded to whole samples (at least one), then zero.
 * The default width, 0, is one sample: a unit sample pulse scaled by the amplitude.
 *
 * @tparam T Scalar type.
 */
template<typename T = double>
struct ImpulseConfig {
    T amplitude{T{1}}; ///< Pulse height (finite)
    T width_s{T{0}};   ///< [s] How long the pulse lasts (≥ 0): round(width_s/Ts) samples, at least one (0: one sample)

    /** @brief True when the amplitude is finite and the width finite and non-negative. */
    [[nodiscard]] constexpr bool valid() const { return damp::isfinite(amplitude) && damp::finite_non_negative(width_s); }

    /** @brief The same configuration in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ImpulseConfig<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct ImpulseResult
 * @brief Impulse design payload: the configuration, the samples the pulse lasts at Ts, and whether
 *        and why the design failed
 */
template<typename T = double>
struct [[nodiscard]] ImpulseResult {
    ImpulseConfig<T> config{};                                ///< Validated impulse configuration
    size_t           width_samples{0};                        ///< The samples at amplitude: width_s/Ts rounded, at least one
    T                Ts{0};                                   ///< [s] Sample period of the runtime's step() clock
    bool             success{false};                          ///< status == DesignStatus::ok
    DesignStatus     status{DesignStatus::invalid_parameter}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ImpulseResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Build an impulse design: the pulse's width in whole samples at @p Ts
 *
 * The width is rounded to the nearest whole number of samples, a width within roundoff of a whole
 * number read as that number, as an InputDelay's θ is, and at least one: `impulse({.amplitude =
 * 2.0, .width_s = 3e-3}, 1e-3)` is 3 samples at 2.
 *
 * @param config The amplitude (finite) and the width [s] (≥ 0)
 * @param Ts     [s] Sample period of the runtime's step() clock (finite and positive)
 * @return The design; refused with invalid_sample_time for a Ts that is not finite and positive,
 *         and with invalid_parameter for an amplitude that is not finite, or a width negative, not
 *         finite, or past the range of a sample count
 */
template<typename T = double>
[[nodiscard]] constexpr ImpulseResult<T> impulse(const ImpulseConfig<T>& config, T Ts) {
    using Result = ImpulseResult<T>;
    if (!damp::finite_positive(Ts)) {
        return detail::refused<Result>(DesignStatus::invalid_sample_time);
    }
    if (!config.valid()) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    const auto samples = detail::nearest_samples(config.width_s, Ts, damp::numeric_limits<size_t>::max() / 4);
    if (!samples) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    Result out{.config = config, .width_samples = damp::max(*samples, size_t{1}), .Ts = Ts};
    return detail::set_status(out, DesignStatus::ok);
}

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Rectangular impulse (finite-width Dirac stand-in).
 *
 * Emits @c amplitude for the design's @c width_samples ticks of step, then zero.
 * @ref done is true after the pulse has finished.
 *
 * @tparam T Scalar type.
 */
template<typename T = float>
class Impulse {
public:
    constexpr Impulse() = default;

    /** @brief From its design: a failed one does not compile when constant-evaluated, and at run time emits zero. */
    constexpr explicit Impulse(const design::ImpulseResult<T>& design)
        : amplitude_(design.config.amplitude),
          width_(design.width_samples),
          valid_(design.success) {
        if (!design.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
    }

    /**
     * @brief Emit the next impulse sample and advance the sample count.
     */
    [[nodiscard]] constexpr T step() {
        if (!valid_ || done()) {
            return T{0};
        }
        const T out = (count_ < width_) ? amplitude_ : T{0};
        ++count_;
        return out;
    }

    [[nodiscard]] constexpr bool done() const {
        return !valid_ || count_ >= width_;
    }

    constexpr void reset() { count_ = 0; }

private:
    T      amplitude_{T{0}};
    size_t width_{1};
    size_t count_{0};
    bool   valid_{false};
};

} // namespace damp
