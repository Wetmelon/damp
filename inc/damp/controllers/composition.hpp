// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file composition.hpp
 * @brief Hands one actuator between a normal law, an experiment, and a backup: SwitchedController.
 *
 * `SwitchedController` is a SISO controller and a SisoLaw, so it nests in another switch and in
 * `simulate_sampled`. An experiment that is not a SISO controller, such as a relay test or a
 * frequency-response driver, runs outside it: switch to `SwitchMode::Experiment` and record each of
 * its commands with `inject(u)`. Laws composed at design time deploy as one `Law`: `design::cascade`,
 * `design::prefilter`, `design::series`, `design::augment`, and `design::actuator_map`.
 *
 * @see concepts.hpp SisoController, SisoLaw
 */

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/detail/siso_command.hpp"
#include "damp/design/actuator_limits.hpp" // IWYU pragma: export
#include "damp/design/detail/limit_options.hpp"
#include "damp/design/options.hpp"
#include "damp/detail/access.hpp"

namespace damp {

/** @brief Names the law of a `SwitchedController` that drives the plant. */
enum class SwitchMode : uint8_t {
    Normal,     ///< The normal controller
    Experiment, ///< The experiment, for commissioning or autotuning
    Backup,     ///< The backup controller
};

/**
 * @brief Switches one command between three SISO controllers, a normal one, an experiment, and a
 *        backup, without a bump.
 *
 * One of the three is active and drives the plant. It is itself a SISO controller, so it nests in
 * another switch.
 *
 * @code
 * constexpr double kTs = 0.01;
 * constexpr design::ActuatorLimits kHeater{.lower = 0.0, .upper = 100.0};
 * static constexpr auto kNormal = design::pid(design::Parallel{.Kp = 2.0, .Ki = 0.5}, kTs, kHeater);
 * static constexpr auto kTest = design::pid(design::Parallel{.Kp = 1.0}, kTs, kHeater);           // a P law for a test
 * static constexpr auto kBackup = design::pid(design::Parallel{.Kp = 0.5, .Ki = 0.05}, kTs, kHeater); // slow and safe
 * static constinit SwitchedController<Law<kNormal, float>, Law<kTest, float>, Law<kBackup, float>> ctrl;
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
 * The three laws drive one actuator. `actuator_limits()` and `actuator_rate_limits()` read the active
 * law's limits on the command and on its rate, and `set_limits()` sets them on every law that holds
 * them. A law's other limits, such as a PID's on its integral, are its own: set them with
 * `normal().set_limits(…)`.
 *
 * | Member | What it is |
 * | --- | --- |
 * | set_mode(m), mode() | switches to another law; the active one |
 * | step(r, y) | one tick of the active law |
 * | track(u, r, y) | in place of `step` while another source drives the plant: the active law tracks u |
 * | back_calculate(u_sat, u_ff) | records the input the plant received, where a stage after the switch clamped the command |
 * | actuator_limits(), actuator_rate_limits() | the active law's limits on the command and on its rate |
 * | set_limits(opts...) | changes the limits given on every law, and keeps the others |
 * | inject(u) | records a command from outside, in experiment mode |
 * | normal() | the normal controller, to retune it or to read its state |
 * | experiment() | the experiment's controller, to set it up or to read its result |
 * | backup() | the backup controller, to retune it or to read its state |
 * | last_command(), valid(), reset() | the last command; whether all three laws run; resets all three |
 * | saturated() | whether the last command is at an end of the active law's limits, where none of the three has an `ActuatorRateLimits` |
 *
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), §3.5: bumpless transfer by tracking
 *
 * @tparam Normal     The normal controller
 * @tparam Experiment The controller that runs the experiment
 * @tparam Backup     The controller to fall back on
 * @tparam T          Scalar type (default: the laws', which have to run in one)
 */
template<typename Normal, typename Experiment, typename Backup, typename T = detail::law_scalar_t<Normal>>
    requires SisoController<Normal, T> && SisoController<Experiment, T> && SisoController<Backup, T>
class SwitchedController {
    static_assert(
        detail::laws_run_in<T, Normal, Experiment, Backup>,
        "A SwitchedController runs its three laws in one scalar: give it all three in the same one, such as Law<kNormal, float>, Law<kTest, float>, and Law<kBackup, float>."
    );

    // ---- members ------------------------------------------------------------------------

    Normal     normal_{};                 ///< The normal law
    Experiment experiment_{};             ///< The experiment, for commissioning or autotuning
    Backup     backup_{};                 ///< The backup law
    SwitchMode mode_{SwitchMode::Normal}; ///< The law that drives the plant
    T          last_u_{T{0}};             ///< The command the last step() returned, inject's, or the input track() recorded
    T          applied_{T{0}};            ///< What the plant last received from the switch: a law switched in starts from it
    bool       handover_{false};          ///< A law was switched in and has not ticked yet

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs a switch of three default-constructed laws, the normal one active. */
    constexpr SwitchedController() { rest(); }

    /** @brief Switches between the laws @p n, @p e, and @p b, with the normal one active. */
    constexpr SwitchedController(const Normal& n, const Experiment& e, const Backup& b)
        : normal_(n), experiment_(e), backup_(b) {
        rest();
    }

    // ---- the mode -----------------------------------------------------------------------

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

    // ---- the tick -----------------------------------------------------------------------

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

    // ---- limits -------------------------------------------------------------------------

    /** @brief Returns the active law's limits on the command, unbounded for a law without them. */
    [[nodiscard]] constexpr design::ActuatorLimits<1, T> actuator_limits() const { return detail::limit_option<design::ActuatorLimits<1, T>>(limits()); }

    /** @brief Returns the active law's limits on the command's rate, unbounded for a law without them. */
    [[nodiscard]] constexpr design::ActuatorRateLimits<1, T> actuator_rate_limits() const { return detail::limit_option<design::ActuatorRateLimits<1, T>>(limits()); }

    /**
     * @brief Changes the limits given, on every law that has them, and keeps the others.
     *
     * It takes `ActuatorLimits` and `ActuatorRateLimits`: one or both, in any order. An end left out is
     * unbounded. Refused (false, nothing changed on any law) for an end that is NaN or ±Inf, a lower end
     * above its upper one, or limits that one of the laws refuses. A limit that the design of one of the
     * laws, a `::Tunable`, left out does not compile. A `Law<kRes, T>`, whose limits are constants of the
     * type, has none to set: it keeps them, and the call still returns true.
     *
     * @param opts The limits to change
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    template<typename... Opts>
        requires(sizeof...(Opts) > 0)
    [[nodiscard]] constexpr bool set_limits(const Opts&... opts) {
        detail::command_limit_kinds::check<Opts...>();
        detail::CommandLimits<T> given{}; // checked here too, for laws that have none to set
        (detail::lay_over(given, opts), ...);
        const auto apply = [&](auto& law) {
            const auto one = [&law](const auto& opt) {
                using L = damp::remove_cvref_t<decltype(law)>;
                if constexpr (HoldsLimits<L> && detail::tells_limit<typename damp::remove_cvref_t<decltype(opt)>::option_kind, L>) {
                    return law.set_limits(opt);
                } else {
                    return true;
                }
            };
            return (one(opts) && ...);
        };
        Normal     n = normal_; // all or none: on copies first, since a law that takes a limit may move its memory inside it
        Experiment e = experiment_;
        Backup     b = backup_;
        if (!given.valid() || !apply(n) || !apply(e) || !apply(b)) {
            return false;
        }
        normal_ = n;
        experiment_ = e;
        backup_ = b;
        return true;
    }

    // ---- state --------------------------------------------------------------------------

    /** @brief Returns the command of the last `step()`, the one the last `inject()` set, or the input the last `track()` recorded. */
    [[nodiscard]] constexpr T last_command() const { return last_u_; }

    /**
     * @brief Returns whether the last command is at an end of the active law's limits.
     *
     * Absent where one of the three laws holds an `ActuatorRateLimits`: the switch does not keep where the last move started.
     */
    [[nodiscard]] constexpr bool saturated() const
        requires(!detail::tells_limit<design::kind::ActuatorRateLimits, Normal> && !detail::tells_limit<design::kind::ActuatorRateLimits, Experiment> && !detail::tells_limit<design::kind::ActuatorRateLimits, Backup>)
    {
        return detail::at_an_end(limits().actuator, ColVec<1, T>{last_u_});
    }

    /** @brief Returns whether all three laws run: each one's `valid()`, with a law that has none counted as running. */
    [[nodiscard]] constexpr bool valid() const { return detail::runs(normal_) && detail::runs(experiment_) && detail::runs(backup_); }

    /** @brief Resets all three laws and the last command, and keeps the mode. */
    constexpr void reset() {
        normal_.reset();
        experiment_.reset();
        backup_.reset();
        rest();
        handover_ = false;
    }

    // ---- the laws -----------------------------------------------------------------------

    // Documented in the class's Member table: a comment between these lines would break their alignment.
    [[nodiscard]] constexpr Normal&           normal() { return normal_; }
    [[nodiscard]] constexpr const Normal&     normal() const { return normal_; }
    [[nodiscard]] constexpr Experiment&       experiment() { return experiment_; }
    [[nodiscard]] constexpr const Experiment& experiment() const { return experiment_; }
    [[nodiscard]] constexpr Backup&           backup() { return backup_; }
    [[nodiscard]] constexpr const Backup&     backup() const { return backup_; }

private:
    // ---- the active law -----------------------------------------------------------------

    /** @brief The records of the last tick where the active law rests: its last command, the point's u on a law about an operating point. */
    constexpr void rest() {
        on_active([&](const auto& law) { last_u_ = detail::last_command_of<T>(law); });
        applied_ = last_u_;
    }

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

    // ---- limits -------------------------------------------------------------------------

    friend struct detail::Access; // a law that runs the switch reads its limits

    /** @brief Returns the active law's limits on the command and on its rate, unbounded for a law without them. */
    [[nodiscard]] constexpr detail::CommandLimits<T> limits() const {
        detail::CommandLimits<T> out{};
        on_active([&out](const auto& law) {
            using L = damp::remove_cvref_t<decltype(law)>;
            if constexpr (detail::tells_limit<design::kind::ActuatorLimits, L>) {
                out.actuator = detail::told_limit<design::kind::ActuatorLimits>(law);
            }
            if constexpr (detail::tells_limit<design::kind::ActuatorRateLimits, L>) {
                out.actuator_rate = detail::told_limit<design::kind::ActuatorRateLimits>(law);
            }
        });
        return out;
    }
};

} // namespace damp
