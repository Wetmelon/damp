// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once


/**
 * @file step.hpp
 * @brief Generates a step of a command, held for a set time or until the plant settles (design::step and its generator Step).
 */


#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"

namespace damp {
namespace design {

/**
 * @struct StepSpec
 * @brief Sets a step's level, how long it is held, and when the plant's output counts as settled.
 *
 * The step is timed when `settle_rate_tol` is 0, the default: it ends after `min_hold`. With a
 * `settle_rate_tol` above 0 it ends when the plant's output has settled. The output, given to
 * `Step::observe(y)` each tick, counts as settled once @f$|dy/dt|@f$ has stayed within the tolerance for
 * `confirm_time`, counted from `min_hold` on. If it never settles, the step ends at
 * `max_hold`.
 *
 * `max_hold` must be at least `min_hold` on a timed step too. Raise both for a hold longer than
 * the default 10 s.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct StepSpec {
    T amplitude{T{1}};                    ///< Level of the command [units of u], finite (default 1)
    T min_hold{static_cast<T>(0.1)};      ///< Shortest hold [s], > 0 (default 0.1): the whole step when settle_rate_tol is 0
    T max_hold{T{10}};                    ///< Longest hold [s], ≥ min_hold (default 10): when a step whose output has not settled ends
    T settle_rate_tol{T{0}};              ///< Largest |dy/dt| that counts as settled [units of y per s], ≥ 0; 0 (default) is a timed step
    T confirm_time{static_cast<T>(0.05)}; ///< Time |dy/dt| must stay within the tolerance [s], ≥ 0 (default 0.05)

    /** @brief Returns true when every field is in its range. */
    [[nodiscard]] constexpr bool valid() const {
        if (!damp::isfinite(amplitude)) {
            return false;
        }
        if (!damp::finite_positive(min_hold)) {
            return false;
        }
        if (!damp::isfinite(max_hold) || max_hold < min_hold) {
            return false;
        }
        if (!damp::finite_non_negative(settle_rate_tol)) {
            return false;
        }
        if (!damp::finite_non_negative(confirm_time)) {
            return false;
        }
        return true;
    }

    /** @brief Returns the same spec in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr StepSpec<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct StepResult
 * @brief Holds the design of a step: its spec, its period, and whether and why it failed.
 */
template<typename T = double>
struct [[nodiscard]] StepResult {
    StepSpec<T>  spec{};                                  ///< The spec it runs
    bool         success{false};                          ///< True when status == DesignStatus::ok
    T            Ts{0};                                   ///< Sample period of step() [s]
    DesignStatus status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief Returns true when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the same design in another scalar. */
    template<typename U>
    constexpr StepResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Designs a step from its level, its hold times, and its settling tolerance, at the sample period Ts.
 *
 * Designs a single step of a command, held for a set time or until the plant's output settles. Use it
 * to record a plant's step response. With a `settle_rate_tol`, the generator watches the plant's
 * output and ends the step once the output has stopped moving, or at `max_hold`. Deploy the result as
 * `Step excitation{res.as<float>()}`, and call `step()` once per tick until `done()`.
 *
 * The step is about 0: add it to the command that holds the plant at rest, `u = u_op + excitation.step()`.
 * Record the time, the command, and the output from a few samples before the step until `done()`, and
 * `design::fit_fopdt` fits a first-order-plus-dead-time model to the record, which `design::pid` tunes
 * on. A `settle_rate_tol` ends the step once the output has settled, which is where the fit needs the
 * record to end.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kStep = design::step({.amplitude = 2.0, .min_hold = 0.1, .max_hold = 5.0, .settle_rate_tol = 0.01}, kTs);
 * static constinit Step excitation{kStep.as<float>()}; // Step<float>
 * // each tick, until excitation.done(): u = u_op + excitation.step(); excitation.observe(y);
 * @endcode
 *
 * @param spec Level, hold times, and settling tolerance.
 * @param Ts     Sample period of `step()` [s], finite and positive.
 * @return Design result (@ref StepResult) holding the spec, Ts, and the status.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: `amplitude` is not finite, `min_hold` is not finite and positive,
 *   `max_hold` is not finite or is below `min_hold`, or `settle_rate_tol` or `confirm_time`
 *   is negative or not finite.
 *
 * @par Algorithm
 * The output's rate is the backward difference @f$(y_k - y_{k-1})/T_s@f$. A sample is quiet when
 * @f$|y_k - y_{k-1}| \le r\,T_s@f$, with @f$r@f$ the `settle_rate_tol`. The step ends when consecutive
 * quiet samples, counted from `min_hold` on, add up to `confirm_time`.
 */
template<typename T = double>
constexpr StepResult<T>
step(const StepSpec<T>& spec, T Ts) {
    StepResult<T> result{.spec = spec, .Ts = Ts};
    return detail::set_status(result, detail::checked_status(damp::finite_positive(Ts), spec.valid()));
}

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Generates a single step of a command, held for a set time or until the plant's output settles.
 *
 * Call `step()` once per tick: it returns the level until the step ends, then 0. When the design has a
 * `settle_rate_tol`, also call `observe(y)` each tick, after `step()`, with the plant's output.
 * `settled()` then tells an output that settled from a step that ended at `max_hold`.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kStep = design::step({.amplitude = 2.0, .min_hold = 0.1, .max_hold = 5.0, .settle_rate_tol = 0.01}, kTs);
 * static constinit Step excitation{kStep.as<float>()}; // Step<float>
 * // each tick, until excitation.done(): u = u_op + excitation.step(); excitation.observe(y);
 * @endcode
 *
 * @tparam T Scalar type (float for embedded deployment)
 */
template<typename T = float>
class Step {
public:
    /** @brief Constructs a generator with no design to run: step() returns 0 and done() is true until it is assigned one. */
    constexpr Step() = default;

    /** @brief Constructs the generator from a design in another scalar, converted with `.as<T>()`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr Step(const design::StepResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : Step(damp::as<T>(result)) {}

    /** @brief Constructs the generator from its design: a failed one does not compile when constant-evaluated, and at run time step() returns 0 and done() is true. */
    constexpr Step(const design::StepResult<T>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : spec_(design.spec), Ts_(design.Ts), valid_(design.success) {
        if (!design.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
    }

    /** @brief Returns the step's level and advances the internal time by Ts; returns 0 once done(). */
    [[nodiscard]] constexpr T step() {
        if (!valid_ || finished_) {
            return T{0};
        }
        const T out = spec_.amplitude;
        ++k_;
        update_done_from_time();
        return out;
    }

    /**
     * @brief Gives the plant's output to the settle detection, which may end the step.
     *
     * Call it once per tick, after step(). The rate needs two outputs, so the first call only stores one.
     * It does nothing on a timed step (`settle_rate_tol` 0).
     *
     * @param y Plant output measured this tick
     */
    constexpr void observe(T y) {
        if (!valid_ || finished_ || !(spec_.settle_rate_tol > T{0}) || !(Ts_ > T{0})) {
            y_prev_ = y;
            have_y_prev_ = true;
            return;
        }
        if (!have_y_prev_) {
            y_prev_ = y;
            have_y_prev_ = true;
            return;
        }
        const T change = damp::abs(y - y_prev_);
        y_prev_ = y;
        if (time() < spec_.min_hold) {
            settle_k_ = 0;
            return;
        }
        if (change <= spec_.settle_rate_tol * Ts_) {
            ++settle_k_;
            if (static_cast<T>(settle_k_) * Ts_ >= spec_.confirm_time) {
                finished_ = true;
                settled_ok_ = true;
            }
        } else {
            settle_k_ = 0;
        }
        update_done_from_time();
    }

    /** @brief Returns true once the step has ended, and for a failed design. */
    [[nodiscard]] constexpr bool done() const {
        return !valid_ || finished_;
    }

    /** @brief Returns true when the output settled or a timed step ran its time; false before the end and when the step ended at `max_hold`. */
    [[nodiscard]] constexpr bool settled() const { return settled_ok_; }

    /** @brief Restarts the step from time 0, the settle detection cleared. */
    constexpr void reset() {
        k_ = 0;
        settle_k_ = 0;
        finished_ = false;
        settled_ok_ = false;
        have_y_prev_ = false;
        y_prev_ = T{0};
    }

    /** @brief Returns the internal time in seconds, k·Ts after k samples (a count, not a running sum of Ts). */
    [[nodiscard]] constexpr T time() const { return static_cast<T>(k_) * Ts_; }

private:
    constexpr void update_done_from_time() {
        if (finished_) {
            return;
        }
        if (spec_.settle_rate_tol > T{0}) {
            if (time() >= spec_.max_hold) {
                finished_ = true;
            }
        } else if (time() >= spec_.min_hold) {
            finished_ = true;
            settled_ok_ = true; // timed step: treat as nominal completion
        }
    }

    design::StepSpec<T> spec_{};             ///< The level, the holds, and the settling test
    T                   Ts_{T{0}};           ///< [s] The period of step(y)
    size_t              k_{0};               ///< Samples emitted by step()
    size_t              settle_k_{0};        ///< Consecutive quiet samples observed
    T                   y_prev_{T{0}};       ///< The last output, for dy/dt
    bool                have_y_prev_{false}; ///< y_prev_ holds an output
    bool                valid_{false};       ///< Built from a successful design
    bool                finished_{false};    ///< The step is over
    bool                settled_ok_{false};  ///< It ended settled, or timed, not at max_hold
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
Step(const design::StepResult<T>&) -> Step<T>;

} // namespace damp
