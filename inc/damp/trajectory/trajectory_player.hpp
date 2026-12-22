// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file trajectory_player.hpp
 * @brief Plays a planned move on a clock: `Trajectory` for one move, and `TrajectoryBank` for one per axis.
 *
 * Every design of a move gives a result with `eval(t)`, a `duration`, and `success` (MotionProfile), so both
 * play any of them. What is particular to a design, such as a peak velocity, is on its result, `profile()`.
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/law_family.hpp"
#include "damp/law.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/trajectory/trajectory_types.hpp" // IWYU pragma: export

namespace damp::trajectory {

namespace detail {
using ::damp::detail::HeldValue; ///< The core's slot of a value held as a member, named once in the trajectory pack

/**
 * @brief The clock of a planned move, the base of every runtime that plays one: it runs from 0 to the
 *        move's duration and stops there
 * @tparam T Scalar type
 */
template<typename T>
class MoveClock {
public:
    /** @brief Rewinds the clock to the start of the move. */
    constexpr void reset() { t_ = T{0}; }

    /** @brief Returns the clock [s], from 0 at the start of the move to duration(). */
    [[nodiscard]] constexpr T time() const { return t_; }
    /** @brief Returns the length of the move [s]. */
    [[nodiscard]] constexpr T duration() const { return duration_; }
    /** @brief Returns true once the clock is at the end of the move. */
    [[nodiscard]] constexpr bool done() const { return t_ >= duration_; }

protected:
    constexpr MoveClock() = default;

    /** @brief The clock at 0, of a move @p duration long. */
    constexpr explicit MoveClock(T duration) : duration_(duration) {}

    /** @brief Rewind the clock, for a new move @p duration long. */
    constexpr void restart(T duration) {
        duration_ = duration;
        t_ = T{0};
    }

    /** @brief Advance by @p dt, no further than the duration, and return the time. One that is not positive and finite leaves it. */
    constexpr T advance(T dt) {
        if (damp::finite_positive(dt)) {
            const T next = t_ + dt;
            t_ = (damp::isfinite(next) && (next < duration_)) ? next : duration_;
        }
        return t_;
    }

private:
    T duration_{T{0}};
    T t_{T{0}};
};

/** @brief What a profile's eval(t) may return: one axis's state, or one for each joint. */
template<typename S, typename T>
inline constexpr bool is_motion_state = damp::is_same_v<S, TrajectoryState<T>>;
template<size_t N, typename T>
inline constexpr bool is_motion_state<damp::array<TrajectoryState<T>, N>, T> = true;

} // namespace detail

/**
 * @brief Requires a planned move that a Trajectory can play: `eval(t)` over [0, duration], `success`, and `status`.
 *
 * `eval(t)` returns a TrajectoryState, or an array of them, one for each joint of a path move. From the end of the
 * move on, it returns the position and the velocity that the move was asked for, bit for bit, also where the move is so short that its
 * duration rounds to 0. A profile whose clock does not start at 0 (a spline's, on its knots) gives its first time with `start_time()`.
 */
template<typename P>
concept MotionProfile = damp::is_floating_point_v<damp::remove_cvref_t<decltype(damp::declval<const P&>().duration)>>
                     && requires(const P& p) {
                            { p.success } -> damp::convertible_to<bool>;
                            { p.status } -> damp::convertible_to<design::DesignStatus>;
                            requires detail::is_motion_state<decltype(p.eval(p.duration)), damp::remove_cvref_t<decltype(p.duration)>>;
                        };

/**
 * @ingroup trajectory
 * @brief Plays a planned move on a clock, one commanded state per tick.
 *
 * `step(dt)` advances the clock and returns the position, velocity, acceleration, and jerk to command: the
 * position is the reference of a control law, and the rest are its feedforward. For a path move
 * (design::cartesian_move, design::topp) it returns one state per joint. Past the end it holds the last
 * state, and `done()` is true.
 *
 * @code
 * constexpr double kTs = 1e-3; // [s]
 * constexpr auto kMove = design::scurve(0.0, 0.2, trajectory::TrajectoryLimits{
 *     .max_velocity = 0.5, .max_acceleration = 2.0, .max_deceleration = 2.0, .max_jerk = 40.0});
 *
 * static constinit Law<kMove, float> move; // a move that failed to plan does not compile
 *
 * const auto ref = move.step(static_cast<float>(kTs)); // each tick
 * @endcode
 *
 * The Law of a `constexpr` plan reads it from flash, and only its clock is in RAM. A move planned at start-up,
 * or one that another replaces, is in RAM: `Trajectory move{plan};`. As a struct's member, its type is
 * `runtime_t<decltype(kMove), float>`, the same as `Law<kMove, float>::Dense`.
 *
 * To go somewhere else mid-move, plan from the state it commands now and hand the result to `set_profile`:
 *
 * @code
 * static constinit trajectory::Trajectory move{kMove.as<float>()}; // in RAM, so another plan can replace it
 *
 * const trajectory::TrajectoryBoundary<float> now{.position = ref.position, .velocity = ref.velocity, .acceleration = ref.acceleration};
 * const bool taken = move.set_profile(design::scurve(now, {.position = goal}, limits)); // false: the old move plays on
 * @endcode
 *
 * design::scurve takes the acceleration too, so nothing steps, on whatever tick the goal comes.
 * design::trapezoidal takes the position and the velocity, and its acceleration steps as on any of its moves.
 *
 * @tparam Profile The planned move's type, deduced from it (see MotionProfile)
 * @tparam Plan    Where the plan lives: a member, the default, or a constant of a `constexpr` plan's Law<kRes, T>
 */
template<MotionProfile Profile, typename Plan = detail::HeldValue<Profile>>
class Trajectory : public detail::MoveClock<damp::remove_cvref_t<decltype(damp::declval<const Profile&>().duration)>> {
    using Clock = detail::MoveClock<damp::remove_cvref_t<decltype(damp::declval<const Profile&>().duration)>>;

public:
    using profile_type = Profile;                                                                ///< Planned profile type
    using value_type = damp::remove_cvref_t<decltype(damp::declval<const Profile&>().duration)>; ///< Scalar type
    using State = decltype(damp::declval<const Profile&>().eval(value_type{}));                  ///< What step and eval return: a TrajectoryState, or an array of one for each joint

    /** @brief Constructs a player with no move, which is not valid() until set_profile gives it one. */
    constexpr Trajectory()
        requires(!Plan::constant)
    = default;

    /** @brief Constructs a player from a planned move, `design::scurve(...).as<T>()`, its clock at 0. */
    constexpr explicit Trajectory(const Profile& profile)
        requires(!Plan::constant)
        : Clock(profile.duration), plan_(profile) {
        (void)detail::design_runs(profile.success, profile.status);
    }

    /** @brief Not API: how a Law<kRes, T> starts. Its plan is the type's, so the design is not read, and nothing converts it at run time. */
    template<MotionProfile Design>
        requires(Plan::constant)
    constexpr explicit Trajectory(const Design& /*design*/) : Clock(Plan::value().duration) {}

    /**
     * @brief Replaces the move and rewinds the clock, to start a new one.
     *
     * Refused (false, nothing changed) for a failed design: the profile that was playing plays on.
     */
    [[nodiscard]] constexpr bool set_profile(const Profile& profile)
        requires(!Plan::constant)
    {
        if (!profile.success) {
            return false;
        }
        plan_.set(profile);
        this->restart(profile.duration);
        return true;
    }

    /**
     * @brief Advances the clock by dt and returns the commanded state at the new time.
     *
     * The clock stops at duration: past the end, `step` keeps returning the final
     * state and `time()` stays exactly `duration()` (no drift on long runs).
     * @param dt Sample period [s]. Non-positive or non-finite values leave the clock unchanged.
     */
    constexpr State step(value_type dt) { return eval(this->advance(dt)); }

    /** @brief Returns the state at time t from the start of the move, and leaves the clock where it is. */
    [[nodiscard]] constexpr State eval(value_type t) const {
        if constexpr (requires { plan_.value().start_time(); }) {
            return profile().eval(profile().start_time() + t);
        } else {
            return profile().eval(t);
        }
    }

    /** @brief Returns true when the move was planned. */
    [[nodiscard]] constexpr bool valid() const { return profile().success; }
    /** @brief Returns the planned profile. */
    [[nodiscard]] constexpr const Profile& profile() const { return plan_.value(); }

private:
    [[no_unique_address]] Plan plan_{}; ///< The plan: a member, or no storage on a `constexpr` plan's Law<kRes, T>
};

/** @brief `Trajectory traj{profile}` deduces the profile type. */
template<typename Profile>
Trajectory(const Profile&) -> Trajectory<Profile>;

/**
 * @ingroup trajectory
 * @brief Plays one planned move per axis, each slowed to the slowest, so that every axis starts and finishes together.
 *
 * Each axis is planned independently (its own minimum-time profile). The bank
 * takes the synchronized duration `T_sync = max_i duration_i` and time-scales
 * every axis to it: axis `i` is evaluated at internal time `t·kᵢ` with
 * `kᵢ = duration_i / T_sync ≤ 1`, and its derivatives are scaled accordingly
 * (velocity ·kᵢ, acceleration ·kᵢ², jerk ·kᵢ³). Time-scaling preserves each path's
 * shape and can only *shrink* velocity/acceleration/jerk, so per-axis limits stay
 * satisfied; the slowest axis runs at its native min-time (kᵢ = 1) and the rest are
 * slowed to land together at `t = T_sync`.
 *
 * Works with any per-axis runtime that exposes `eval(t)`, `duration()` and
 * `valid()` — a @ref Trajectory over any profile family (homogeneous
 * across the bank). Two plans' `Law<kRes, T>` are two types, so a bank of Laws
 * plays one plan on every axis, as on a gantry's two motors.
 *
 * @note Time-scaling scales the velocities at the *ends* too, to `Vi·kᵢ` and `Vf·kᵢ`, and the accelerations there by
 *       `kᵢ²`. So a bank of moves planned one by one is for moves from rest to rest: an axis that is moving when the
 *       bank takes its move steps in velocity on the first tick, all but the slowest. For axes that move, plan them
 *       together, `design::scurve(starts, targets, limits)` or `design::trapezoidal`: every move then has one duration and keeps its ends. A
 *       Trajectory plays that group, and so does a bank of its `axes`, each at a scale of 1.
 *
 * @tparam NAxes          Number of axes
 * @tparam AxisTrajectory Per-axis runtime type (e.g. Trajectory<Profile>)
 */
template<size_t NAxes, typename AxisTrajectory>
class TrajectoryBank : public detail::MoveClock<decltype(AxisTrajectory{}.duration())> {
public:
    using value_type = decltype(AxisTrajectory{}.duration());
    using State = TrajectoryState<value_type>;
    using StateArray = damp::array<State, NAxes>;

    constexpr TrajectoryBank() = default;

    /** @brief Constructs a bank from one trajectory per axis, each planned on its own. */
    constexpr explicit TrajectoryBank(const damp::array<AxisTrajectory, NAxes>& axes) : axes_(axes) { sync(); }

    /** @brief Replaces every axis's move and rewinds the clock: false, with nothing changed, where one is not valid(). */
    [[nodiscard]] constexpr bool set_axes(const damp::array<AxisTrajectory, NAxes>& axes) {
        for (size_t i = 0; i < NAxes; ++i) {
            if (!axes[i].valid()) {
                return false;
            }
        }
        axes_ = axes;
        sync();
        return true;
    }

    /**
     * @brief Replace one axis and rewind the clock (re-synchronizes the bank). Refused (false,
     *        nothing changed) where @p traj is not valid() or there is no axis @p i.
     */
    [[nodiscard]] constexpr bool set_axis(size_t i, const AxisTrajectory& traj) {
        if (i >= NAxes || !traj.valid()) {
            return false;
        }
        axes_[i] = traj;
        sync();
        return true;
    }

    /** @brief Returns every axis's state at the common time t, from 0 to duration(). */
    [[nodiscard]] constexpr StateArray eval(value_type t) const {
        StateArray out{};
        for (size_t i = 0; i < NAxes; ++i) {
            const value_type k = scale_[i];
            // At the end, the axis's own end: t·k may round to just short of it, where the axis still decelerates.
            State s = axes_[i].eval((t >= this->duration()) ? axes_[i].duration() : (t * k));
            s.velocity *= k;
            s.acceleration *= k * k;
            s.jerk *= k * k * k;
            out[i] = s;
        }
        return out;
    }

    /**
     * @brief Advances the common clock by dt and returns every axis's state.
     *
     * The clock stops at duration (T_sync): past the end, `step` keeps returning the
     * final states and `time()` stays exactly `duration()` (no drift on long runs).
     * @param dt Sample period [s]. Non-positive or non-finite values leave the clock unchanged.
     */
    constexpr StateArray step(value_type dt) { return eval(this->advance(dt)); }

    /** @brief Returns true when every axis is valid(). */
    [[nodiscard]] constexpr bool valid() const { return valid_; }
    /** @brief Returns how much slower than its own plan axis i runs, ≤ 1. */
    [[nodiscard]] constexpr value_type scale(size_t i) const { return scale_[i]; }
    /** @brief Returns the trajectory of axis i. */
    [[nodiscard]] constexpr const AxisTrajectory& axis(size_t i) const { return axes_[i]; }

private:
    /** @brief Scale the axes to the slowest, and rewind the clock. */
    constexpr void sync() {
        valid_ = (NAxes > 0);
        value_type longest{0};
        for (size_t i = 0; i < NAxes; ++i) {
            valid_ = valid_ && axes_[i].valid();
            longest = damp::max(longest, axes_[i].duration());
        }
        for (size_t i = 0; i < NAxes; ++i) {
            // The slowest is not divided: fast-math may multiply by a rounded 1/longest, and its end velocity would be off by that.
            scale_[i] = (axes_[i].duration() < longest) ? (axes_[i].duration() / longest) : value_type{1};
        }
        this->restart(longest);
    }

    damp::array<AxisTrajectory, NAxes> axes_{};
    damp::array<value_type, NAxes>     scale_{};
    bool                               valid_{false};
};

} // namespace damp::trajectory

namespace damp::detail {

/** @brief The plan of the `constexpr` design @p Res in @p T, converted at compile time: its Law's constant of the type. */
template<const auto& Res, typename T>
inline constexpr auto plan_in = damp::as<T>(Res);

/**
 * @brief Every planned move deploys as Trajectory. Law<kRes, T> holds the plan as a constant of the
 *        type, in flash; ::Tunable and ::Dense hold it as a member, which set_profile replaces.
 */
template<trajectory::MotionProfile Profile>
struct law_family<Profile> {
    template<const auto& Res, typename T>
    using dense = trajectory::Trajectory<damp::remove_cvref_t<decltype(damp::as<T>(damp::declval<const Profile&>()))>>; ///< The plan as a member
    template<const auto& Res, typename T>
    using tunable = dense<Res, T>; ///< The same: a plan has no structure to keep
    template<const auto& Res, typename T>
    using constant = trajectory::Trajectory<damp::remove_cvref_t<decltype(plan_in<Res, T>)>, TypeConstant<plan_in<Res, T>>>; ///< The plan as a constant of the type
};

} // namespace damp::detail
