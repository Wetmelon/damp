// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file composition.hpp
 * @brief Composes SISO laws: Cascade runs an outer law around an inner one, and SwitchedController
 *        hands one actuator between a normal law, an experiment, and a backup.
 *
 * `Cascade` takes a reading for each loop, `step(r, y_outer, y_inner)`, so it is not itself a SISO
 * controller: one shared reading would regulate the inner loop to the outer one. Its outer law runs
 * on one tick in N of the inner one with `design::InnerTicks{N}`, and its handover is
 * `track(u, r, y_outer, y_inner)`. `SwitchedController` is a SISO controller and a SisoLaw, so it
 * nests in a cascade, in another switch, and in `simulate_sampled`. An experiment that is not a SISO
 * controller, such as a relay test or a frequency-response driver, runs outside it: switch to
 * `SwitchMode::Experiment` and record each of its commands with `inject(u)`.
 *
 * @see concepts.hpp SisoController, SisoLaw
 */

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/detail/siso_command.hpp"
#include "damp/design/actuator_limits.hpp" // IWYU pragma: export
#include "damp/design/detail/limit_options.hpp"
#include "damp/design/inner_ticks.hpp" // IWYU pragma: export
#include "damp/design/status.hpp"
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
 * @par An outer loop slower than the inner one
 * Built with `design::InnerTicks{N}`, the cascade runs its outer law on one tick in N, and the
 * inner law on every tick, on the outer command held in between: `step` is called at the inner
 * law's rate. It is the timing `design::close_loop` models with the same option, so an outer law
 * designed on that closed loop runs as it was designed. The outer design takes the closed inner
 * loop as its plant, discrete at the outer period, in the form of `design::pid` without `Ts`:
 * @code
 * // A DC motor, v to [i; ω]: its current loop at 10 kHz, and its speed loop at 1 kHz on it
 * constexpr double     kTs = 1e-4; // the current loop's period
 * constexpr StateSpace kMotor{
 *     .A = Matrix{{-500.0, -50.0}, {100.0, -2.0}},
 *     .B = Matrix{{1000.0}, {0.0}},
 *     .C = Matrix{{1.0, 0.0}, {0.0, 1.0}},
 * };
 * static constexpr auto kCurrent = design::pid(design::Parallel{.Kp = 3.0, .Ki = 1500.0}, kTs);
 * // The closed current loop, i held at its reference and ω read, sampled at one tick in 10
 * static constexpr auto kInner = design::close_loop(kMotor, kCurrent, design::InnerOutputs{0}, design::OuterOutputs{1},
 *                                                   design::InnerTicks{10});
 * static constexpr auto kSpeed = design::pid(kInner, design::LoopShape{.crossover = 300.0, .mode = PIDMode::PI}); // at 1 ms
 * static constinit Cascade<Law<kSpeed, float>, Law<kCurrent, float>> cascade{design::InnerTicks{10}};
 * // each tick of the current loop: v = cascade.step(w_ref, w, i);
 * @endcode
 * Where both laws report a `sample_time()`, the outer law's must be N times the inner law's, to a
 * few ulps, and without `InnerTicks` the same as the inner law's: otherwise `valid()` is false, and a
 * cascade built under constant evaluation does not compile. So does N = 0. The first `step` after construction or `reset()` runs the outer law, and
 * `track` keeps the count as `step` does. A tick that runs the outer law costs it; the others cost
 * the inner law alone.
 *
 * @par Limits and anti-windup
 * The cascade's command is the inner law's, so its limits are too: `actuator_limits()`, the other
 * getters, and `set_limits()` forward to the inner law. The outer law's limits bound the inner
 * reference (a current command, a speed command), and are set on it, `outer().set_limits(…)`.
 *
 * While the inner command is clamped, the inner loop cannot follow its reference. The cascade then
 * tells the outer law that its command was held at the last one the inner loop could follow, and
 * the outer law holds as against a clamp of its own, once for the outer tick: an outer law with a
 * tracking time unwinds once for it. This happens when the inner law is at its
 * output limit (`actuator_limits()`), when its move is at its move limit (`actuator_rate_limits()`
 * times its sample period), and when a clamp is reported with `back_calculate`. An inner law
 * without `actuator_limits()` tells only through `back_calculate`.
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
 * | actuator_limits(), actuator_rate_limits(), integral_limits(), disturbance_limits(), state_limits() | the inner law's limits, those it has |
 * | set_limits(opts...) | changes the inner law's limits given, and keeps the others |
 * | last_command(), valid(), reset() | the last command; whether both laws run; resets both |
 * | inner_ticks() | the inner ticks per outer tick, `design::InnerTicks::per_outer_tick` |
 * | outer(), inner() | the two laws |
 *
 * @see design::close_loop, which gives the closed inner loop as the plant of the outer design
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), §3.5: anti-windup by conditional
 *      integration and by tracking, and bumpless transfer
 *
 * @tparam Outer The outer controller, a SISO controller
 * @tparam Inner The inner controller, a SISO controller
 * @tparam T     Scalar type (default: the laws', which have to run in one)
 */
template<typename Outer, typename Inner, typename T = detail::law_scalar_t<Outer>>
    requires SisoController<Outer, T> && SisoController<Inner, T>
class Cascade {
    static_assert(
        detail::laws_run_in<T, Outer, Inner>,
        "A Cascade runs its two laws in one scalar: give it both in the same one, such as Law<kOuter, float> and Law<kInner, float>, or runtimes built from outer.as<float>() and inner.as<float>()."
    );

    // ---- members ------------------------------------------------------------------------

    Outer  outer_{};       ///< The outer law, ticked once per inner_ticks() ticks of the inner
    Inner  inner_{};       ///< The inner law, which drives the plant every tick
    T      r_held_{T{0}};  ///< The outer command of the last tick that went out uncut: where a clamp of the inner command holds it
    T      r_inner_{T{0}}; ///< The outer command of the last tick: the inner law's reference
    T      u_cmd_{T{0}};   ///< The command the last step() returned, or the input track() recorded
    T      applied_{T{0}}; ///< The input applied last tick, as the inner law records it: the base of its next move
    size_t per_outer_{1};  ///< Inner ticks per outer tick (design::InnerTicks)
    size_t tick_{0};       ///< The inner tick within the outer one: the outer law runs at 0
    bool   cut_{false};    ///< An inner command of this outer tick was cut off, and the outer law told

public:
    // ---- constructors -------------------------------------------------------------------

    /**
     * @brief Constructs a cascade of two default-constructed laws, both on every tick.
     *
     * Under constant evaluation, two laws whose periods differ (a `Law<kRes, T>` of each) do not
     * compile: give the ratio, `design::InnerTicks{N}`. At run time they leave `valid()` false.
     */
    constexpr Cascade() {
        rest();
        refuse_if_unpaced();
    }

    /**
     * @brief Runs the outer law @p outer around the inner law @p inner, both on every tick.
     *
     * Under constant evaluation, two laws whose periods differ do not compile. At run time they
     * leave `valid()` false.
     */
    constexpr Cascade(const Outer& outer, const Inner& inner)
        : outer_(outer), inner_(inner) {
        rest();
        refuse_if_unpaced();
    }

    /**
     * @brief Runs the outer law on one tick in @p ticks of the inner law, both laws default-constructed
     *        (a `Law<kRes, T>` of each).
     *
     * Under constant evaluation, a count of 0 or two laws whose periods are not in that ratio does
     * not compile. At run time it leaves `valid()` false.
     */
    constexpr explicit Cascade(design::InnerTicks ticks)
        : per_outer_(ticks.per_outer_tick) {
        rest();
        refuse_if_unpaced();
    }

    /**
     * @brief Runs the outer law @p outer on one tick in @p ticks of the inner law @p inner.
     *
     * Under constant evaluation, a count of 0 or two laws whose periods are not in that ratio does
     * not compile. At run time it leaves `valid()` false.
     */
    constexpr Cascade(const Outer& outer, const Inner& inner, design::InnerTicks ticks)
        : outer_(outer), inner_(inner), per_outer_(ticks.per_outer_tick) {
        rest();
        refuse_if_unpaced();
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Runs one tick, the outer law and then the inner law on its command, and returns the
     *        command.
     *
     * With `design::InnerTicks{N}`, the outer law runs on one tick in N, and the inner law runs on
     * its last command in between.
     *
     * @param r       Reference of the outer loop
     * @param y_outer Measurement of the outer loop, such as a position or a voltage
     * @param y_inner Measurement of the inner loop, such as a velocity or a current
     * @return The inner law's command
     */
    [[nodiscard]] constexpr T step(T r, T y_outer, T y_inner) {
        if (outer_tick()) {
            if (!cut_) {
                r_held_ = r_inner_; // the last outer tick went out uncut: the inner loop could follow its reference
            }
            cut_ = false;
            r_inner_ = outer_.step(r, y_outer);
        }
        const T from = applied_; // the inner law's move is from the input applied last tick
        u_cmd_ = inner_.step(r_inner_, y_inner);
        applied_ = u_cmd_;
        if constexpr (detail::tells_limit<design::kind::ActuatorLimits, Inner>) {
            if constexpr (detail::Access::holds_limit<Inner, design::kind::ActuatorLimits>) { // a `constexpr` design's Law without an ActuatorLimits: nothing to check
                const auto lim = detail::told_limit<design::kind::ActuatorLimits>(inner_);
                if (!cut_ && !(lim.lower(0) < u_cmd_ && u_cmd_ < lim.upper(0))) {
                    hold_outer(); // the inner command is on its limit
                }
            }
        }
        if constexpr (detail::Access::has_actuator_move<Inner>) {
            if constexpr (detail::Access::holds_limit<Inner, design::kind::ActuatorRateLimits>) { // the move a tick, formed where the limit was set; none without an ActuatorRateLimits
                if (!cut_ && on_move_limit(detail::Access::actuator_move(inner_), from)) {
                    hold_outer(); // the inner command's move is on its limit
                }
            }
        } else if constexpr (detail::tells_limit<design::kind::ActuatorRateLimits, Inner>) {
            static_assert(requires(const Inner& in) { in.sample_time(); }, "A move limit is a rate per second: the Cascade reads the inner law's move over its sample_time().");
            if (!cut_ && on_move_limit(detail::move_box(detail::told_limit<design::kind::ActuatorRateLimits>(inner_), static_cast<T>(inner_.sample_time())), from)) {
                hold_outer(); // the inner command's move is on its limit
            }
        }
        return u_cmd_;
    }

    /**
     * @brief Takes the place of `step` while another source drives the plant, so that the next
     *        command starts from @p u.
     *
     * The outer law tracks @p y_inner at (@p r, @p y_outer), on the ticks `step` would run it,
     * and the inner law tracks @p u at (@p y_inner, @p y_inner).
     *
     * @param u       The input applied to the plant
     * @param r       Reference of the outer loop
     * @param y_outer Measurement of the outer loop
     * @param y_inner Measurement of the inner loop
     */
    constexpr void track(T u, T r, T y_outer, T y_inner)
        requires SisoTracking<Outer, T> && SisoTracking<Inner, T>
    {
        if (outer_tick()) {
            outer_.track(y_inner, r, y_outer);
        }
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

    // ---- limits -------------------------------------------------------------------------

    /** @brief Returns the inner law's limits on the command. */
    [[nodiscard]] constexpr auto actuator_limits() const
        requires requires(const Inner& in) { in.actuator_limits(); }
    {
        return inner_.actuator_limits();
    }

    /** @brief Returns the inner law's limits on the command's rate. */
    [[nodiscard]] constexpr auto actuator_rate_limits() const
        requires requires(const Inner& in) { in.actuator_rate_limits(); }
    {
        return inner_.actuator_rate_limits();
    }

    /** @brief Returns the inner law's limits on the integral term, on one that has it. */
    [[nodiscard]] constexpr auto integral_limits() const
        requires requires(const Inner& in) { in.integral_limits(); }
    {
        return inner_.integral_limits();
    }

    /** @brief Returns the inner law's limits on the disturbance estimate, on one that has it: an ADRC, or an LQG with a disturbance model. */
    [[nodiscard]] constexpr auto disturbance_limits() const
        requires requires(const Inner& in) { in.disturbance_limits(); }
    {
        return inner_.disturbance_limits();
    }

    /** @brief Returns the inner law's limit on what its gain's outer terms ask of one state, on an LQ law. */
    [[nodiscard]] constexpr auto state_limits() const
        requires requires(const Inner& in) { in.state_limits(); }
    {
        return inner_.state_limits();
    }

    /**
     * @brief Changes the inner law's limits given, from the next tick on, and keeps the others.
     *
     * It takes the options that the inner law's `set_limits` takes, and refuses them (false, nothing
     * changed) as it does. The outer law's are set with `outer().set_limits(…)`.
     *
     * @param opts The limits to change
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    template<typename... Opts>
        requires requires(Inner& in, const Opts&... o) { in.set_limits(o...); }
    [[nodiscard]] constexpr bool set_limits(const Opts&... opts) {
        return inner_.set_limits(opts...);
    }

    // ---- state --------------------------------------------------------------------------

    /**
     * @brief Returns whether both laws run: each one's `valid()`, with a law that has none counted
     *        as running, and the outer law's period `inner_ticks()` times the inner law's where both
     *        report one.
     */
    [[nodiscard]] constexpr bool valid() const { return detail::runs(outer_) && detail::runs(inner_) && paced(); }

    /** @brief Returns the inner law's ticks per tick of the outer law: 1 without `design::InnerTicks`. */
    [[nodiscard]] constexpr size_t inner_ticks() const { return per_outer_; }

    /** @brief Resets both laws and the last command; the next `step` runs the outer law. */
    constexpr void reset() {
        outer_.reset();
        inner_.reset();
        rest();
        cut_ = false;
        tick_ = 0;
    }

    /** @brief Returns the command of the last `step()`, or the input the last `track()` recorded. */
    [[nodiscard]] constexpr T last_command() const { return u_cmd_; }

    // ---- the laws -----------------------------------------------------------------------

    /** @brief Returns the outer law, to retune it or to read its state. */
    [[nodiscard]] constexpr Outer&       outer() { return outer_; }
    [[nodiscard]] constexpr const Outer& outer() const { return outer_; }
    /** @brief Returns the inner law, to retune it or to read its state. */
    [[nodiscard]] constexpr Inner&       inner() { return inner_; }
    [[nodiscard]] constexpr const Inner& inner() const { return inner_; }

private:
    // ---- the tick -----------------------------------------------------------------------

    /** @brief The records of the last tick where the two laws rest: each one's last command, the point's u on a law about an operating point. */
    constexpr void rest() {
        r_inner_ = detail::last_command_of<T>(outer_);
        r_held_ = r_inner_;
        u_cmd_ = detail::last_command_of<T>(inner_);
        applied_ = u_cmd_;
    }

    /** @brief Whether this tick runs the outer law, and on to the next tick of the count. */
    [[nodiscard]] constexpr bool outer_tick() {
        const bool now = tick_ == 0;
        tick_ = (tick_ + 1 >= per_outer_) ? size_t{0} : tick_ + 1;
        return now;
    }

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

    // ---- the pacing ---------------------------------------------------------------------

    /** @brief Whether the count is at least 1, and, where both laws report a period, the outer one is the count times the inner one, to a few ulps. */
    [[nodiscard]] constexpr bool paced() const {
        if (per_outer_ == 0) {
            return false;
        }
        if constexpr (requires(const Outer& o, const Inner& i) { o.sample_time() + i.sample_time(); }) {
            const T outer = static_cast<T>(outer_.sample_time());
            const T inner = static_cast<T>(per_outer_) * static_cast<T>(inner_.sample_time());
            return damp::abs(outer - inner) <= T{4} * eps<T>() * (damp::abs(outer) + damp::abs(inner));
        } else {
            return true;
        }
    }

    /** @brief A count of 0, or laws whose periods are not in its ratio (1 without InnerTicks), does not compile under constant evaluation. */
    constexpr void refuse_if_unpaced() const {
        if (!paced() && damp::is_constant_evaluated()) {
            detail::design_refused::periods_not_in_ratio_of_InnerTicks_N(); // constant-evaluated: InnerTicks{0}, or an outer law not at N times the inner law's period
        }
    }
};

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
 * One of the three is active and drives the plant. It is itself a SISO controller, so it nests in a
 * `Cascade` or another switch.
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
