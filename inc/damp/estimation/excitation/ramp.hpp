// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once


/**
 * @file ramp.hpp
 * @brief Generates a ramp to a target at a set rate (design::ramp and its generator Ramp).
 */


#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"

namespace damp {
namespace design {

/**
 * @struct RampSpec
 * @brief Sets a ramp's target, its rate, and how long the target is held.
 *
 * The command starts at 0 and reaches `target` after `|target| / rate`.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct RampSpec {
    T target{T{1}};      ///< Value the ramp ends at [units of u], finite, of either sign (default 1)
    T rate{T{1}};        ///< Magnitude of the slope [units of u per s], finite and > 0 (default 1)
    T hold_at_end{T{0}}; ///< Time at the target before done() is true [s], finite and ≥ 0 (default 0)

    /** @brief Returns true when every field is in its range. */
    [[nodiscard]] constexpr bool valid() const {
        if (!damp::isfinite(target)) {
            return false;
        }
        if (!damp::finite_positive(rate)) {
            return false;
        }
        if (!damp::finite_non_negative(hold_at_end)) {
            return false;
        }
        return true;
    }

    /** @brief Returns the same spec in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr RampSpec<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct RampResult
 * @brief Holds the design of a ramp: its spec, its period, and whether and why it failed.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct [[nodiscard]] RampResult {
    RampSpec<T>  spec{};                                  ///< The spec it runs
    bool         success{false};                          ///< True when status == DesignStatus::ok
    T            Ts{0};                                   ///< Sample period of step() [s]; 0 is for step(t) alone
    DesignStatus status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief Returns true when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the same design in another scalar. */
    template<typename U>
    constexpr RampResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Designs a ramp from its target, its rate, and its hold time, at the sample period Ts.
 *
 * Designs a ramp, which moves a command from 0 to a target at a constant rate and holds it there. Use
 * it to take a plant to a test level without a step. Deploy the result as
 * `Ramp excitation{res.as<float>()}`, and call `step()` once per tick. The command stays at the target
 * after `done()`.
 *
 * The ramp starts at 0: add it to the command that holds the plant at its operating point,
 * `u = u_op + excitation.step()`, and the command moves from `u_op` to `u_op + target`.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kRamp = design::ramp({.target = -2.0, .rate = 4.0, .hold_at_end = 0.5}, kTs); // -2 after 0.5 s
 * static constinit Ramp excitation{kRamp.as<float>()}; // Ramp<float>
 * // each tick, until excitation.done(): u = u_op + excitation.step();
 * @endcode
 *
 * @param spec Target, rate, and hold time.
 * @param Ts     Sample period of `step()` [s], finite and ≥ 0. At 0 (the default) `step()` does not advance: evaluate the signal with `step(t)`.
 * @return Design result (@ref RampResult) holding the spec, Ts, and the status.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is negative or not finite.
 * - `invalid_parameter`: `target` is not finite, `rate` is not finite and positive, or
 *   `hold_at_end` is negative or not finite.
 */
template<typename T = double>
constexpr RampResult<T>
ramp(const RampSpec<T>& spec, T Ts = T{0}) {
    RampResult<T> result{.spec = spec, .Ts = Ts};
    return detail::set_status(result, detail::checked_status(damp::finite_non_negative(Ts), spec.valid()));
}

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Generates a ramp, which moves a command from 0 to a target at a constant rate and holds it there.
 *
 * Call `step()` once per tick: it returns the ramp's value, then the target. `done()` is true once the
 * target has been held for `hold_at_end`, and `step()` goes on returning the target after that.
 * `step(t)` evaluates the signal at a time you give and does not move the internal time.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kRamp = design::ramp({.target = -2.0, .rate = 4.0, .hold_at_end = 0.5}, kTs); // -2 after 0.5 s
 * static constinit Ramp excitation{kRamp.as<float>()}; // Ramp<float>
 * // each tick, until excitation.done(): u = u_op + excitation.step();
 * @endcode
 *
 * @tparam T Scalar type (float for embedded deployment)
 */
template<typename T = float>
class Ramp {
public:
    /** @brief Constructs a generator with no design to run: step() returns 0 and done() is true until it is assigned one. */
    constexpr Ramp() = default;

    /** @brief Constructs the generator from a design in another scalar, converted with `.as<T>()`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr Ramp(const design::RampResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : Ramp(damp::as<T>(result)) {}

    /** @brief Constructs the generator from its design: a failed one does not compile when constant-evaluated, and at run time step() returns 0 and done() is true. */
    constexpr Ramp(const design::RampResult<T>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : spec_(design.spec), ramp_s_(design.success ? (damp::abs(design.spec.target) / design.spec.rate) : T{0}), Ts_(design.Ts), valid_(design.success) {
        if (!design.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
    }

    /**
     * @brief Returns the ramp's value at the time @p t, and does not move the internal time.
     * @param t Time [s]; a negative one reads as 0
     * @return The ramp's value, the target from ramp_duration() on
     */
    [[nodiscard]] constexpr T step(T t) const {
        if (!valid_) {
            return T{0};
        }

        const T tc = damp::max(t, T{0});
        const T tr = ramp_duration();
        if (tc >= tr) {
            return spec_.target;
        }

        const T slope = damp::copysign(spec_.rate, spec_.target);
        return slope * tc;
    }

    /** @brief Returns the ramp's value at the internal time, and advances that time by Ts. */
    [[nodiscard]] constexpr T step() {
        const T out = step(elapsed());
        if (Ts_ > T{0} && !done()) {
            ++k_;
        }
        return out;
    }

    /** @brief Returns true when the ramp and its hold are over at the time @p t [s], t ≥ ramp_duration() + hold_at_end, and for a failed design. */
    [[nodiscard]] constexpr bool done(T t) const {
        if (!valid_) {
            return true;
        }
        return t >= (ramp_duration() + spec_.hold_at_end);
    }

    /** @brief Returns true when the ramp and its hold are over at the internal time, and for a failed design. */
    [[nodiscard]] constexpr bool done() const {
        return done(elapsed());
    }

    /** @brief Restarts the ramp from time 0. */
    constexpr void reset() {
        k_ = 0;
    }

    /** @brief Returns the time the command takes to reach the target [s], |target| / rate; 0 for a failed design. */
    [[nodiscard]] constexpr T ramp_duration() const { return ramp_s_; }

private:
    /** @brief Returns the internal time k·Ts (a sample count, not a running sum of Ts). */
    [[nodiscard]] constexpr T elapsed() const { return static_cast<T>(k_) * Ts_; }

    design::RampSpec<T> spec_{};       ///< The target, the rate, and the hold
    T                   ramp_s_{T{0}}; ///< [s] |target|/rate, formed at construction (0 for a failed design)
    T                   Ts_{T{0}};     ///< [s] The period of step()
    size_t              k_{0};         ///< Samples emitted by step()
    bool                valid_{false}; ///< Built from a successful design
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
Ramp(const design::RampResult<T>&) -> Ramp<T>;

} // namespace damp
