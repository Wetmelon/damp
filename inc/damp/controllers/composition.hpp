// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file composition.hpp
 * @brief SISO composition: cascade and switched controller / experiment paths.
 *
 * - Cascade — outer.step(r, y_outer) → inner.step(outer_u, y_inner)
 * - SwitchedController — Normal | Experiment | Backup ownership of u
 *
 * SwitchedController stays on the SisoController concept so it nests and drops
 * into simulate_sampled / multi-rate harnesses, and is a SisoLaw itself. Cascade takes a distinct measurement for each loop
 * (step(r, y_outer, y_inner)) and is not a SisoController — one shared y would regulate the inner
 * loop to the outer measurement; its handover is track(u, r, y_outer, y_inner). Experiments
 * (relay, FRF drivers) that are not SisoControllers are not stored inside SwitchedController;
 * call SwitchedController::set_mode and feed the experiment yourself, or wrap a thin
 * SisoController adapter that holds the experiment output.
 *
 * @see concepts.hpp SisoController, SisoLaw
 */

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/detail/siso_command.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp" // eps
#include "damp/toolbox/bounds.hpp"

namespace damp {

/**
 * @brief Runs two SISO controllers in cascade: the outer one's command is the inner one's
 *        reference.
 *
 * It is for an outer position or voltage loop around an inner velocity or current loop. Each loop
 * has its own measurement, so a cascade is not itself a SISO controller.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * static constexpr auto kSpeed = design::pid(design::Parallel{.Kp = 4.0, .Ki = 2.0}, kTs);
 * static constexpr auto kCurrent = design::pid(design::Parallel{.Kp = 1.0, .Ki = 50.0}, kTs);
 * static constinit Cascade<Law<kSpeed, float>, Law<kCurrent, float>> cascade;
 * // each tick:
 * float u = cascade.step(speed_ref, speed, current);
 * @endcode
 *
 * @par Limits and anti-windup
 * The cascade's command is the inner law's, so its limits are too: `limits()` and `set_limits()`
 * forward to the inner law. The outer law's limits bound the inner reference (a current command, a
 * speed command), and are set on it, `outer().set_limits(…)`.
 *
 * While the inner command is clamped, the inner loop cannot follow its reference. The cascade then
 * tells the outer law that its command was held at the last one the inner loop could follow, and
 * the outer law holds as against a clamp of its own. This happens when the inner law is at its
 * output limit (`limits().actuator`), when its move is at its move limit (`limits().actuator_rate`
 * times its sample period), and when a clamp is reported with `back_calculate`. An inner law
 * without `limits()` tells only through `back_calculate`.
 *
 * @par Handing over
 * While another source drives the plant (an operator, another law), call
 * `track(u, r, y_outer, y_inner)` in place of `step`. The inner reference follows the inner
 * measurement, as in the manual mode of a process cascade: the outer law tracks `y_inner`, and the
 * inner law tracks u. The next `step` at the same readings returns u where both laws have an
 * integral to preload and stay inside their limits. An outer law with nothing to preload starts
 * from its own command.
 *
 * | Member | What it is |
 * | --- | --- |
 * | step(r, y_outer, y_inner) | one tick: the outer law, then the inner law on its command |
 * | track(u, r, y_outer, y_inner) | in place of `step` while another source drives the plant |
 * | back_calculate(u_sat, u_ff) | records the input the plant received, where a stage after the cascade clamped the command |
 * | limits(), set_limits(lim) | the inner law's limits; changes them at run time |
 * | last_command(), valid(), reset() | the last command; whether both laws run; resets both |
 * | outer(), inner() | the two laws |
 *
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), §3.5: anti-windup by conditional
 *      integration and by tracking, and bumpless transfer
 *
 * @tparam Outer The outer controller, a SISO controller
 * @tparam Inner The inner controller, a SISO controller
 * @tparam T     Scalar type (default: float)
 */
template<typename Outer, typename Inner, typename T = float>
    requires SisoController<Outer, T> && SisoController<Inner, T>
class Cascade {
public:
    /** @brief Constructs a cascade of two default-constructed laws. */
    constexpr Cascade() = default;

    /** @brief Runs the outer law @p outer around the inner law @p inner. */
    constexpr Cascade(const Outer& outer, const Inner& inner)
        : outer_(outer), inner_(inner) {}

    /**
     * @brief Runs one tick, the outer law and then the inner law on its command, and returns the
     *        command.
     *
     * @param r       Reference of the outer loop
     * @param y_outer Measurement of the outer loop, such as a position or a voltage
     * @param y_inner Measurement of the inner loop, such as a velocity or a current
     * @return The inner law's command
     */
    [[nodiscard]] constexpr T step(T r, T y_outer, T y_inner) {
        if (!cut_) {
            r_held_ = r_inner_; // the last tick went out uncut: the inner loop could follow its reference
        }
        const T from = applied_; // the inner law's move is from the input applied last tick
        r_inner_ = outer_.step(r, y_outer);
        u_cmd_ = inner_.step(r_inner_, y_inner);
        applied_ = u_cmd_;
        cut_ = false;
        if constexpr (requires { inner_.limits().actuator.lower(0); }) {
            if constexpr (detail::holds_actuator_limit_v<Inner>) { // a `constexpr` design's Law without an ActuatorLimits: nothing to check
                const auto lim = inner_.limits().actuator;
                if (!(lim.lower(0) < u_cmd_ && u_cmd_ < lim.upper(0))) {
                    hold_outer(); // the inner command is on its limit
                }
            }
        }
        if constexpr (detail::Access::has_actuator_move<Inner>) {
            if constexpr (detail::holds_move_limit_v<Inner>) { // the move a tick, formed where the limit was set; none without an ActuatorRateLimits
                if (!cut_ && on_move_limit(detail::Access::actuator_move(inner_), from)) {
                    hold_outer(); // the inner command's move is on its limit
                }
            }
        } else if constexpr (requires { inner_.limits().actuator_rate.lower(0); }) {
            static_assert(requires(const Inner& in) { in.sample_time(); }, "A move limit is a rate per second: the Cascade reads the inner law's move over its sample_time().");
            if (!cut_ && on_move_limit(detail::move_box(inner_.limits().actuator_rate, static_cast<T>(inner_.sample_time())), from)) {
                hold_outer(); // the inner command's move is on its limit
            }
        }
        return u_cmd_;
    }

    /**
     * @brief Takes the place of `step` while another source drives the plant, so that the next
     *        command starts from @p u.
     *
     * The outer law tracks @p y_inner at (@p r, @p y_outer), and the inner law tracks @p u at
     * (@p y_inner, @p y_inner).
     *
     * @param u       The input applied to the plant
     * @param r       Reference of the outer loop
     * @param y_outer Measurement of the outer loop
     * @param y_inner Measurement of the inner loop
     */
    constexpr void track(T u, T r, T y_outer, T y_inner)
        requires SisoTracking<Outer, T> && SisoTracking<Inner, T>
    {
        outer_.track(y_inner, r, y_outer);
        inner_.track(u, y_inner, y_inner);
        r_held_ = y_inner;
        r_inner_ = y_inner;
        u_cmd_ = u;
        applied_ = u;
        cut_ = false;
    }

    /**
     * @brief Records the input the plant received, so that neither law winds up against a clamp
     *        after the cascade.
     *
     * The inner law takes it. Where the clamp cut the command off, the outer law holds too, as
     * against the inner law's own limit.
     *
     * @param u_sat The input the plant received
     * @param u_ff  What was added to the command before the clamp
     */
    constexpr void back_calculate(T u_sat, T u_ff = T{0}) {
        inner_.back_calculate(u_sat, u_ff);
        applied_ = u_sat - u_ff;
        const T asked = u_cmd_ + u_ff;
        if (!cut_ && damp::abs(u_sat - asked) > T{4} * eps<T>() * (damp::abs(u_sat) + damp::abs(asked))) {
            hold_outer();
        }
    }

    /** @brief Returns the inner law's limits, which are the cascade's: its command is the inner law's. */
    [[nodiscard]] constexpr auto limits() const
        requires ReadsLimits<Inner>
    {
        return inner_.limits();
    }

    /**
     * @brief Changes the inner law's limits, from the next tick on.
     *
     * Refused (false, nothing changed) as the inner law refuses them. The outer law's are set with
     * `outer().set_limits(…)`.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    template<typename Limits>
        requires HoldsLimits<Inner> && requires(Inner& in, const Limits& l) { in.set_limits(l); }
    [[nodiscard]] constexpr bool set_limits(const Limits& lim) {
        return inner_.set_limits(lim);
    }

    /** @brief Returns whether both laws run: each one's `valid()`, with a law that has none counted as running. */
    [[nodiscard]] constexpr bool valid() const { return detail::runs(outer_) && detail::runs(inner_); }

    /** @brief Resets both laws and the last command. */
    constexpr void reset() {
        outer_.reset();
        inner_.reset();
        r_held_ = T{0};
        r_inner_ = T{0};
        u_cmd_ = T{0};
        applied_ = T{0};
        cut_ = false;
    }

    /** @brief Returns the command of the last `step()`, or the input the last `track()` recorded. */
    [[nodiscard]] constexpr T last_command() const { return u_cmd_; }

    /** @brief Returns the outer law, to retune it or to read its state. */
    [[nodiscard]] constexpr Outer&       outer() { return outer_; }
    [[nodiscard]] constexpr const Outer& outer() const { return outer_; }
    /** @brief Returns the inner law, to retune it or to read its state. */
    [[nodiscard]] constexpr Inner&       inner() { return inner_; }
    [[nodiscard]] constexpr const Inner& inner() const { return inner_; }

private:
    /** @brief The inner command was cut off this tick: the outer command holds at the last one the inner loop could follow. */
    constexpr void hold_outer() {
        cut_ = true;
        outer_.back_calculate(r_held_, T{0});
    }

    /** @brief Whether this tick's command moved from @p from to an end of the tick's move box @p moves (the inner law's rate times its T_s), to a few ulps: an unbounded end, ±max(), is never reached. */
    [[nodiscard]] constexpr bool on_move_limit(const Bounds<1, T>& moves, T from) const {
        const T move = u_cmd_ - from;
        const T tol = T{4} * eps<T>() * (damp::abs(u_cmd_) + damp::abs(from));
        return move >= moves.upper(0) - tol || move <= moves.lower(0) + tol;
    }

    Outer outer_{};
    Inner inner_{};
    T     r_held_{T{0}};  ///< The outer command of the last tick that went out uncut: where a clamp of the inner command holds it
    T     r_inner_{T{0}}; ///< The outer command of the last tick: the inner law's reference
    T     u_cmd_{T{0}};   ///< The command the last step() returned, or the input track() recorded
    T     applied_{T{0}}; ///< The input applied last tick, as the inner law records it: the base of its next move
    bool  cut_{false};    ///< The last tick's inner command was cut off
};

/** @brief Names a `Cascade`, of two PI controllers or of any two SISO controllers. */
template<typename Outer, typename Inner, typename T = float>
using CascadePPI = Cascade<Outer, Inner, T>;

/** @brief Names the law of a `SwitchedController` that drives the plant. */
enum class SwitchMode : uint8_t {
    Normal,     ///< The normal controller
    Experiment, ///< The experiment, for commissioning or autotuning
    Backup,     ///< The backup controller
};

/**
 * @brief Holds the limits of a `SwitchedController`, on its command and on the command's move.
 *
 * Unbounded by default. `SwitchedController::limits` reads the active law's, and `set_limits` sets
 * them on every law.
 */
template<typename T = float>
struct SwitchedLimits {
    Bounds<1, T> actuator{};      ///< The command u [lower, upper]
    Bounds<1, T> actuator_rate{}; ///< The command's rate [lower, upper], in u's units per second

    /** @brief The same limits in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr SwitchedLimits<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Switches one command between three SISO controllers, a normal one, an experiment, and a
 *        backup, without a bump.
 *
 * One of the three is active and drives the plant. It is itself a SISO controller, so it nests in a
 * `Cascade` or another switch.
 *
 * @code
 * // Normal, Relay and Backup are SISO controllers, such as a PIController<float> or a Law<kRes, float>
 * static constinit SwitchedController<Normal, Relay, Backup> ctrl;
 * // each tick:
 * float u = ctrl.step(r, y);
 * // on a fault:
 * ctrl.set_mode(SwitchMode::Backup);
 * @endcode
 *
 * @par Switching
 * `set_mode(m)` resets the law it switches to, so no old state drives the plant. At the next tick,
 * a law with `track(u, r, y)` first tracks the input the plant last received, and then runs. Its
 * first command is that input where the law can preload it: a PID's integral, a super-twisting
 * law's v. A law without `track` starts from its reset state.
 *
 * @par An experiment from outside
 * The experiment is a controller too: wrap a relay or a frequency-response driver in a small
 * adapter with `step(r, y)`. Where its command comes from elsewhere, switch to
 * `SwitchMode::Experiment` and record each command with `inject(u)`.
 *
 * @par Limits
 * The three laws drive one actuator. `limits()` reads the active law's limits on the command and on
 * its move, and `set_limits()` sets them on every law that holds them. A law's other limits, such
 * as a PID's on its integral, are its own: set them with `normal().set_limits(…)`.
 *
 * | Member | What it is |
 * | --- | --- |
 * | set_mode(m), mode() | switches to another law; the active one |
 * | step(r, y) | one tick of the active law |
 * | track(u, r, y) | in place of `step` while another source drives the plant: the active law tracks u |
 * | back_calculate(u_sat, u_ff) | records the input the plant received, where a stage after the switch clamped the command |
 * | limits(), set_limits(lim) | the limits on the command and its move (`SwitchedLimits`); changes them on every law |
 * | inject(u) | records a command from outside, in experiment mode |
 * | normal() | the normal controller, to retune it or to read its state |
 * | experiment() | the experiment's controller, to set it up or to read its result |
 * | backup() | the backup controller, to retune it or to read its state |
 * | last_command(), valid(), reset() | the last command; whether all three laws run; resets all three |
 *
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), §3.5: bumpless transfer by tracking
 *
 * @tparam Normal     The normal controller
 * @tparam Experiment The controller that runs the experiment
 * @tparam Backup     The controller to fall back on
 * @tparam T          Scalar type (default: float)
 */
template<typename Normal, typename Experiment, typename Backup, typename T = float>
    requires SisoController<Normal, T> && SisoController<Experiment, T> && SisoController<Backup, T>
class SwitchedController {
public:
    /** @brief Constructs a switch of three default-constructed laws, the normal one active. */
    constexpr SwitchedController() = default;

    /** @brief Switches between the laws @p n, @p e, and @p b, with the normal one active. */
    constexpr SwitchedController(const Normal& n, const Experiment& e, const Backup& b)
        : normal_(n), experiment_(e), backup_(b) {}

    /** @brief Returns which law is active. */
    [[nodiscard]] constexpr SwitchMode mode() const { return mode_; }

    /**
     * @brief Switches to the law of mode @p m, which starts from the input the plant last received.
     *
     * It resets that law. The preload comes with the next tick, which has the reference and the
     * measurement. The mode already active changes nothing.
     *
     * @param m The mode to switch to
     */
    constexpr void set_mode(SwitchMode m) {
        if (m == mode_) {
            return;
        }
        mode_ = m;
        on_active([](auto& law) { law.reset(); });
        handover_ = true;
    }

    /**
     * @brief Runs one tick of the active law and returns its command.
     *
     * @param r Reference
     * @param y Measurement
     * @return The active law's command
     */
    [[nodiscard]] constexpr T step(T r, T y) {
        on_active([&](auto& law) {
            if constexpr (requires { law.track(applied_, r, y); }) {
                if (handover_) {
                    law.track(applied_, r, y); // the step below at this (r, y) returns what the plant last received
                }
            }
            last_u_ = law.step(r, y);
        });
        handover_ = false;
        applied_ = last_u_;
        return last_u_;
    }

    /**
     * @brief Takes the place of `step(r, y)` while another source drives the plant, so that the
     *        next command starts from @p u.
     *
     * The active law tracks @p u at (@p r, @p y), and one without `track` keeps its state. @p u is
     * recorded as the command applied, and a law switched in next starts from it.
     *
     * @param u The input applied to the plant
     * @param r Reference
     * @param y Measurement
     */
    constexpr void track(T u, T r, T y) {
        on_active([&](auto& law) {
            if constexpr (requires { law.track(u, r, y); }) {
                law.track(u, r, y);
            }
        });
        handover_ = false;
        last_u_ = u;
        applied_ = u;
    }

    /**
     * @brief Records the input the plant received, where a stage after the switch clamped the
     *        command.
     *
     * The active law takes it, and a law switched in next starts from `u_sat − u_ff`.
     *
     * @param u_sat The input the plant received
     * @param u_ff  What was added to the command before the clamp
     */
    constexpr void back_calculate(T u_sat, T u_ff = T{0}) {
        on_active([&](auto& law) { law.back_calculate(u_sat, u_ff); });
        applied_ = u_sat - u_ff;
    }

    /**
     * @brief Records the command of an experiment that runs outside the switch.
     *
     * It applies in `SwitchMode::Experiment` alone, and does nothing in another mode. A law
     * switched in next starts from @p u.
     *
     * @param u The command the experiment applied
     */
    constexpr void inject(T u) {
        if (mode_ == SwitchMode::Experiment) {
            last_u_ = u;
            applied_ = u;
        }
    }

    /** @brief Returns the command of the last `step()`, the one the last `inject()` set, or the input the last `track()` recorded. */
    [[nodiscard]] constexpr T last_command() const { return last_u_; }

    /** @brief Returns the active law's limits on the command and on its move, unbounded for a law without them. */
    [[nodiscard]] constexpr SwitchedLimits<T> limits() const {
        SwitchedLimits<T> out{};
        on_active([&](const auto& law) {
            if constexpr (requires { law.limits().actuator; }) {
                out.actuator = law.limits().actuator;
            }
            if constexpr (requires { law.limits().actuator_rate; }) {
                out.actuator_rate = law.limits().actuator_rate;
            }
        });
        return out;
    }

    /**
     * @brief Changes the limits on the command and on its move, on every law that holds them.
     *
     * Each law keeps its other limits. Refused (false, nothing changed on any law) for an end that is
     * NaN or ±Inf, a lower end above its upper one, or limits that one of the laws refuses, such as a
     * `::Tunable` whose design left out a limit that @p lim bounds. A `Law<kRes, T>`, whose limits are
     * constants of the type, has none to set: it keeps them, and the call still returns true.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_limits(const SwitchedLimits<T>& lim) {
        if (!lim.actuator.valid() || !lim.actuator_rate.valid()) {
            return false;
        }
        const auto apply = [&](auto& law) {
            if constexpr (requires { law.limits().actuator; law.set_limits(law.limits()); }) {
                auto own = law.limits();
                own.actuator = lim.actuator;
                if constexpr (requires { own.actuator_rate = lim.actuator_rate; }) {
                    own.actuator_rate = lim.actuator_rate;
                }
                return law.set_limits(own); // its other limits are its own, already boxes
            } else {
                return true;
            }
        };
        Normal     n = normal_; // all or none: on copies first, since a law that takes a limit may move its memory inside it
        Experiment e = experiment_;
        Backup     b = backup_;
        if (!apply(n) || !apply(e) || !apply(b)) {
            return false;
        }
        normal_ = n;
        experiment_ = e;
        backup_ = b;
        return true;
    }

    /** @brief Returns whether all three laws run: each one's `valid()`, with a law that has none counted as running. */
    [[nodiscard]] constexpr bool valid() const { return detail::runs(normal_) && detail::runs(experiment_) && detail::runs(backup_); }

    /** @brief Resets all three laws and the last command, and keeps the mode. */
    constexpr void reset() {
        normal_.reset();
        experiment_.reset();
        backup_.reset();
        last_u_ = T{0};
        applied_ = T{0};
        handover_ = false;
    }

    // Documented in the class's Member table: a comment between these lines would break their alignment.
    [[nodiscard]] constexpr Normal&           normal() { return normal_; }
    [[nodiscard]] constexpr const Normal&     normal() const { return normal_; }
    [[nodiscard]] constexpr Experiment&       experiment() { return experiment_; }
    [[nodiscard]] constexpr const Experiment& experiment() const { return experiment_; }
    [[nodiscard]] constexpr Backup&           backup() { return backup_; }
    [[nodiscard]] constexpr const Backup&     backup() const { return backup_; }

private:
    /** @brief Call @p f on the law of the active mode. */
    template<typename F>
    constexpr void on_active(F&& f) {
        switch (mode_) {
            case SwitchMode::Experiment:
                f(experiment_);
                break;
            case SwitchMode::Backup:
                f(backup_);
                break;
            case SwitchMode::Normal:
            default:
                f(normal_);
                break;
        }
    }

    /** @brief Call @p f on the law of the active mode, read only. */
    template<typename F>
    constexpr void on_active(F&& f) const {
        switch (mode_) {
            case SwitchMode::Experiment:
                f(experiment_);
                break;
            case SwitchMode::Backup:
                f(backup_);
                break;
            case SwitchMode::Normal:
            default:
                f(normal_);
                break;
        }
    }

    Normal     normal_{};
    Experiment experiment_{};
    Backup     backup_{};
    SwitchMode mode_{SwitchMode::Normal};
    T          last_u_{T{0}};    ///< The command the last step() returned, inject's, or the input track() recorded
    T          applied_{T{0}};   ///< What the plant last received from the switch: a law switched in starts from it
    bool       handover_{false}; ///< A law was switched in and has not ticked yet
};

} // namespace damp
