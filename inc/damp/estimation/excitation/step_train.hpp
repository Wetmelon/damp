// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file step_train.hpp
 * @brief Generates a train of steps between two opposite levels (design::step_train and its generator StepTrain).
 */


#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"

namespace damp {
namespace design {

/**
 * @struct StepTrainSpec
 * @brief Sets a step train's two levels, how long each is held, and how many cycles it runs.
 *
 * One cycle is `+amplitude` for `hold`, then `-amplitude` for `hold`. The train lasts
 * `2 * cycles * hold`.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct StepTrainSpec {
    T      amplitude{T{1}};           ///< Level A of the command, which alternates between +A and −A [units of u], finite and > 0 (default 1)
    T      hold{static_cast<T>(0.1)}; ///< Time each level is held [s], finite and > 0 (default 0.1)
    size_t cycles{1};                 ///< Number of cycles, each one +A then −A, ≥ 1 (default 1)

    /** @brief Returns true when every field is in its range. */
    [[nodiscard]] constexpr bool valid() const {
        if (!damp::finite_positive(amplitude)) {
            return false;
        }
        if (!damp::finite_positive(hold)) {
            return false;
        }
        if (cycles == 0) {
            return false;
        }
        return true;
    }

    /** @brief Returns the same spec in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr StepTrainSpec<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct StepTrainResult
 * @brief Holds the design of a step train: its spec, its period, and whether and why it failed.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct [[nodiscard]] StepTrainResult {
    StepTrainSpec<T> spec{};                                  ///< The spec it runs
    bool             success{false};                          ///< True when status == DesignStatus::ok
    T                Ts{0};                                   ///< Sample period of step() [s]; 0 is for step(t) alone
    DesignStatus     status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief Returns true when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the same design in another scalar. */
    template<typename U>
    constexpr StepTrainResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Designs a step train from its level, its hold time, and its number of cycles, at the sample period Ts.
 *
 * Designs a step train, which alternates a command between two opposite levels for a set number of
 * cycles. Use it to excite a plant with repeated steps in both directions. Deploy the result as
 * `StepTrain excitation{res.as<float>()}`, and call `step()` once per tick until `done()`.
 *
 * The signal is about 0: add it to the command that holds the plant at its operating point,
 * `u = u_op + excitation.step()`, and keep the sum inside the actuator's limits.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kTrain = design::step_train({.amplitude = 0.5, .hold = 0.2, .cycles = 4}, kTs);
 * static constinit StepTrain excitation{kTrain.as<float>()}; // StepTrain<float>
 * // each tick, until excitation.done(): u = u_op + excitation.step();
 * @endcode
 *
 * @param spec Level, hold time, and number of cycles.
 * @param Ts     Sample period of `step()` [s], finite and ≥ 0. At 0 (the default) `step()` does not advance: evaluate the signal with `step(t)`.
 * @return Design result (@ref StepTrainResult) holding the spec, Ts, and the status.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is negative or not finite.
 * - `invalid_parameter`: `amplitude` or `hold` is not finite and positive, or `cycles` is 0.
 */
template<typename T = double>
constexpr StepTrainResult<T>
step_train(const StepTrainSpec<T>& spec, T Ts = T{0}) {
    StepTrainResult<T> result{.spec = spec, .Ts = Ts};
    return detail::set_status(result, detail::checked_status(damp::finite_non_negative(Ts), spec.valid()));
}

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Generates a step train, which alternates a command between two opposite levels for a set number of cycles.
 *
 * Call `step()` once per tick: it returns `+amplitude` or `-amplitude` until the cycles are complete,
 * then 0. `step(t)` evaluates the signal at a time you give and does not move the internal time.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kTrain = design::step_train({.amplitude = 0.5, .hold = 0.2, .cycles = 4}, kTs);
 * static constinit StepTrain excitation{kTrain.as<float>()}; // StepTrain<float>
 * // each tick, until excitation.done(): u = u_op + excitation.step();
 * @endcode
 *
 * @tparam T Scalar type (float for embedded deployment)
 */
template<typename T = float>
class StepTrain {
public:
    /** @brief Constructs a generator with no design to run: step() returns 0 and done() is true until it is assigned one. */
    constexpr StepTrain() = default;

    /** @brief Constructs the generator from a design in another scalar, converted with `.as<T>()`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr StepTrain(const design::StepTrainResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : StepTrain(damp::as<T>(result)) {}

    /** @brief Constructs the generator from its design: a failed one does not compile when constant-evaluated, and at run time step() returns 0 and done() is true. */
    constexpr StepTrain(const design::StepTrainResult<T>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : spec_(design.spec), inv_hold_((design.success && detail::invertible(design.spec.hold)) ? (T{1} / design.spec.hold) : T{0}), Ts_(design.Ts), valid_(design.success) {
        if (!design.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
    }

    /**
     * @brief Returns the step train's value at the time @p t, and does not move the internal time.
     * @param t Time [s]; a negative one reads as 0
     * @return `+amplitude` or `-amplitude`, or 0 once the cycles are complete
     */
    [[nodiscard]] constexpr T step(T t) const {
        if (!valid_) {
            return T{0};
        }

        const T tc = damp::max(t, T{0});
        if (done(tc)) {
            return T{0};
        }

        const auto segment = static_cast<size_t>(damp::floor(tc * inv_hold_)); // t/hold, by 1/hold formed at construction
        return (segment % 2u == 0u) ? spec_.amplitude : -spec_.amplitude;
    }

    /** @brief Returns the step train's value at the internal time, and advances that time by Ts. */
    [[nodiscard]] constexpr T step() {
        const T out = step(elapsed());
        if (Ts_ > T{0} && !done()) {
            ++k_;
        }
        return out;
    }

    /** @brief Returns true when the cycles are complete at the time @p t [s], t ≥ 2·cycles·hold, and for a failed design. */
    [[nodiscard]] constexpr bool done(T t) const {
        if (!valid_) {
            return true;
        }
        const T total = static_cast<T>(2u * spec_.cycles) * spec_.hold;
        return t >= total;
    }

    /** @brief Returns true when the cycles are complete at the internal time, and for a failed design. */
    [[nodiscard]] constexpr bool done() const {
        return done(elapsed());
    }

    /** @brief Restarts the step train from time 0. */
    constexpr void reset() {
        k_ = 0;
    }

private:
    /** @brief Returns the internal time k·Ts (a sample count, not a running sum of Ts). */
    [[nodiscard]] constexpr T elapsed() const { return static_cast<T>(k_) * Ts_; }

    design::StepTrainSpec<T> spec_{};         ///< The level, the hold, and the cycles
    T                        inv_hold_{T{0}}; ///< 1/hold, formed at construction
    T                        Ts_{T{0}};       ///< [s] The period of step()
    size_t                   k_{0};           ///< Samples emitted by step()
    bool                     valid_{false};   ///< Built from a successful design
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
StepTrain(const design::StepTrainResult<T>&) -> StepTrain<T>;

} // namespace damp
