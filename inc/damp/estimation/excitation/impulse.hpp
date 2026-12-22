// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file impulse.hpp
 * @brief Generates a rectangular pulse of a set height and width (design::impulse and its generator Impulse).
 */


#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/systems/detail/delay_split.hpp" // nearest_samples

namespace damp {
namespace design {

/**
 * @struct ImpulseSpec
 * @brief Sets an impulse's height and its width.
 *
 * The pulse is `amplitude` for `width`, rounded to whole samples (at least one), then 0. The default
 * width, 0, is one sample.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct ImpulseSpec {
    T amplitude{T{1}}; ///< Height of the pulse [units of u], finite (default 1)
    T width{T{0}};     ///< Width of the pulse [s], finite and ≥ 0: width/Ts samples, rounded, and at least one (default 0: one sample)

    /** @brief Returns true when every field is in its range. */
    [[nodiscard]] constexpr bool valid() const { return damp::isfinite(amplitude) && damp::finite_non_negative(width); }

    /** @brief Returns the same spec in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ImpulseSpec<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct ImpulseResult
 * @brief Holds the design of an impulse: its spec, the samples the pulse lasts at Ts, and
 *        whether and why it failed.
 */
template<typename T = double>
struct [[nodiscard]] ImpulseResult {
    ImpulseSpec<T> spec{};                                  ///< The spec it runs
    size_t         width_samples{0};                        ///< Width of the pulse in samples: width/Ts rounded, at least one
    T              Ts{0};                                   ///< Sample period of step() [s]
    bool           success{false};                          ///< True when status == DesignStatus::ok
    DesignStatus   status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief Returns true when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the same design in another scalar. */
    template<typename U>
    constexpr ImpulseResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Designs an impulse from its height and its width, at the sample period Ts.
 *
 * Designs an impulse, a rectangular pulse of a set height and width, then 0. It stands in for a Dirac
 * impulse whose area is the height times the width. Use it to record a plant's impulse response.
 * Deploy the result as `Impulse excitation{res.as<float>()}`, and call `step()` once per tick.
 *
 * The width is rounded to the nearest whole number of samples, at least one. A width within rounding
 * error of a whole number is read as that number, as an `InputDelay`'s is: 3 ms at a `Ts` of 1 ms is
 * 3 samples.
 *
 * The signal is about 0: add it to the command that holds the plant at its operating point,
 * `u = u_op + excitation.step()`, and keep the sum inside the actuator's limits.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kPulse = design::impulse({.amplitude = 2.0, .width = 3e-3}, kTs);
 * static constinit Impulse excitation{kPulse.as<float>()}; // Impulse<float>
 * // each tick: u = u_op + excitation.step();
 * @endcode
 *
 * @param spec Height and width.
 * @param Ts     Sample period of `step()` [s], finite and positive.
 * @return Design result (@ref ImpulseResult) holding the spec, the width in samples, Ts, and the status.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: `amplitude` is not finite, or `width` is negative, not finite, or more
 *   samples than a count holds.
 */
template<typename T = double>
constexpr ImpulseResult<T> impulse(const ImpulseSpec<T>& spec, T Ts) {
    using Result = ImpulseResult<T>;
    if (!damp::finite_positive(Ts)) {
        return detail::refused<Result>(DesignStatus::invalid_sample_time);
    }
    if (!spec.valid()) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    const auto samples = detail::nearest_samples(spec.width, Ts, damp::numeric_limits<size_t>::max() / 4);
    if (!samples) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    Result out{.spec = spec, .width_samples = damp::max(*samples, size_t{1}), .Ts = Ts};
    return detail::set_status(out, DesignStatus::ok);
}

/** @brief Refuses a call without `Ts`. */
template<typename T = double>
constexpr auto impulse(const ImpulseSpec<T>& spec) {
    detail::refuse_without_ts<T>();
    return impulse(spec, T{0});
}

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Generates an impulse, a rectangular pulse of a set height and width, then 0.
 *
 * Call `step()` once per tick: it returns the height for the design's `width_samples` ticks, then 0.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kPulse = design::impulse({.amplitude = 2.0, .width = 3e-3}, kTs);
 * static constinit Impulse excitation{kPulse.as<float>()}; // Impulse<float>
 * // each tick: u = u_op + excitation.step();
 * @endcode
 *
 * @tparam T Scalar type (float for embedded deployment)
 */
template<typename T = float>
class Impulse {
public:
    /** @brief Constructs a generator with no design to run: step() returns 0 and done() is true until it is assigned one. */
    constexpr Impulse() = default;

    /** @brief Constructs the generator from a design in another scalar, converted with `.as<T>()`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr Impulse(const design::ImpulseResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : Impulse(damp::as<T>(result)) {}

    /** @brief Constructs the generator from its design: a failed one does not compile when constant-evaluated, and at run time step() returns 0 and done() is true. */
    constexpr Impulse(const design::ImpulseResult<T>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : amplitude_(design.spec.amplitude),
          width_(design.width_samples),
          valid_(design.success) {
        if (!design.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
    }

    /** @brief Returns the next sample of the impulse, and 0 once the pulse is over. */
    [[nodiscard]] constexpr T step() {
        if (!valid_ || done()) {
            return T{0};
        }
        const T out = (k_ < width_) ? amplitude_ : T{0};
        ++k_;
        return out;
    }

    /** @brief Returns true once the pulse is over, and for a failed design. */
    [[nodiscard]] constexpr bool done() const {
        return !valid_ || k_ >= width_;
    }

    /** @brief Restarts the impulse from its first sample. */
    constexpr void reset() { k_ = 0; }

private:
    T      amplitude_{T{0}}; ///< The pulse's height
    size_t width_{1};        ///< The pulse's width in samples
    size_t k_{0};            ///< Samples emitted by step()
    bool   valid_{false};    ///< Built from a successful design
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
Impulse(const design::ImpulseResult<T>&) -> Impulse<T>;

} // namespace damp
