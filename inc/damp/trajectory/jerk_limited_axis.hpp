// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file jerk_limited_axis.hpp
 * @brief Follows a moving velocity target online, under velocity, acceleration, and jerk limits: `JerkLimitedAxis`.
 *
 * Use it where the move is not known ahead: a joystick, a line speed, or the output of a planner of your own. A move
 * with a known end is planned instead, by scurve.hpp.
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/trajectory/detail/axis_limits.hpp"
#include "damp/trajectory/move_limits.hpp"      // IWYU pragma: export
#include "damp/trajectory/trajectory_types.hpp" // IWYU pragma: export

namespace damp::detail {

/** @brief The options a JerkLimitedAxis takes, in its constructor and in set_limits: its limits. */
using jerk_limited_axis_options = option_set<kind::VelocityLimit, kind::AccelerationLimit, kind::DecelerationLimit, kind::JerkLimit>;

} // namespace damp::detail

namespace damp::trajectory {

namespace detail {
using ::damp::detail::jerk_limited_axis_options;
} // namespace detail

/** @brief Holds an online axis's velocity and acceleration. */
template<typename T = float>
struct AxisState {
    T velocity{T{0}};     ///< Velocity [LU/s]
    T acceleration{T{0}}; ///< Acceleration [LU/s²]
};

/**
 * @brief Sets how a JerkLimitedAxis goes to its target.
 *
 * A distance e from the target asks for the acceleration ωc·e, so inside the limits the axis
 * follows as a first-order lag of time constant 1/ωc, with ωc its bandwidth.
 */
template<typename T = float>
struct AxisGains {
    T bandwidth{T{0}};        ///< Bandwidth ωc at which the axis follows its target [rad/s], > 0
    T min_deceleration{T{0}}; ///< Least deceleration toward a target of 0 [LU/s²], ≥ 0: a stop ends sooner than the lag's tail. 0, or left out, leaves the tail

    /** @brief Returns true when bandwidth is positive, min_deceleration is not negative, and both are finite. */
    [[nodiscard]] constexpr bool valid() const { return damp::finite_positive(bandwidth) && damp::finite_non_negative(min_deceleration); }

    /** @brief Converts the gains to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr AxisGains<damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @ingroup trajectory
 * @brief Follows a moving velocity target on one axis, under velocity, acceleration, and jerk limits.
 *
 * @code
 * static constinit trajectory::JerkLimitedAxis axis{
 *     1e-3f, {.bandwidth = 5.0f}, design::VelocityLimit{1.0f}, design::AccelerationLimit{2.0f}, design::DecelerationLimit{4.0f}, design::JerkLimit{20.0f}
 * };
 * const float v = axis.step(stick); // every 1 ms: the velocity to command
 * @endcode
 *
 * There are three ticks, and one per period moves the axis:
 *
 * | Tick | What it follows |
 * | --- | --- |
 * | `step(target)` | a target velocity, in proportion to the distance to it |
 * | `step_acceleration(a, target)` | the acceleration of a generator of your own, and still lands on the target |
 * | `step_jerk(j)` | a jerk, as it is |
 *
 * The first two also take override jerks, from a virtual wall, a tip-over guard, or a fault ramp: the one that
 * leaves the axis slowest wins over the target. All of them share the axis's one state, so none winds up.
 *
 * Its limits are the options that design::trajectory takes, each a number. The axis stops on its target, and on ± the
 * velocity limit, without passing it wherever the limits leave the room. The AccelerationLimit holds where it speeds up, and
 * the DecelerationLimit where it slows down, in either direction. An axis outside a limit, which was lowered or which
 * reset() put it past, comes back under it at the jerk limit.
 *
 * It is kinematics alone, with no mass and no force: a friction or a dead-zone inverse (toolbox/conditioning.hpp)
 * goes after it.
 *
 * @tparam T Scalar type
 *
 * @see "On-Line Trajectory Generation in Robotic Systems" (Kröger, 2010)
 * @see "Process Control Systems" (Shinskey, 1996), selector and override control
 */
template<typename T = float>
class JerkLimitedAxis {
public:
    using value_type = T; ///< Scalar type

    // ---- construction -------------------------------------------------------------------

    /**
     * @brief Constructs an axis at rest, stepped every Ts.
     *
     * What is out of range does not compile under constant evaluation; at run time it leaves the
     * axis not valid(), and every step holds its state.
     *
     * @param Ts    Sample period [s]
     * @param gains How it goes to its target
     * @param opts  Its limits, in any order: a design::VelocityLimit, a design::AccelerationLimit, and a design::JerkLimit, and a
     *              design::DecelerationLimit where it brakes harder or softer than it speeds up
     */
    template<typename... Opts>
    constexpr JerkLimitedAxis(T Ts, const AxisGains<T>& gains, const Opts&... opts)
        : limits_(limits_from(detail::AxisLimits<T>{}, opts...)), gains_(gains), k_(limits_, Ts), Ts_(Ts) {
        static_assert(
            detail::jerk_limited<Opts...> || !Known::template known<Opts...>, // another option has its own message
            "JerkLimitedAxis stops within its limits: give it a VelocityLimit, an AccelerationLimit, and a JerkLimit, and a DecelerationLimit where it brakes "
            "harder or softer than it speeds up."
        );
        valid_ = detail::design_runs(damp::finite_positive(Ts), design::DesignStatus::invalid_sample_time)
              && detail::design_runs(k_.valid(limits_) && gains.valid(), design::DesignStatus::invalid_parameter);
    }

    /** @brief Returns true when the axis has limits, a period, and gains it can move with. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }
    /** @brief Returns the velocity and acceleration after the last step. */
    [[nodiscard]] constexpr const AxisState<T>& state() const { return x_; }
    /** @brief Returns the jerk that the last step applied [LU/s³]. */
    [[nodiscard]] constexpr T last_jerk() const { return last_jerk_; }
    /** @brief Returns true when an override won the last step. */
    [[nodiscard]] constexpr bool override_active() const { return override_active_; }
    /** @brief Returns the sample period [s]. */
    [[nodiscard]] constexpr T sample_time() const { return Ts_; }

    // ---- limits and gains ---------------------------------------------------------------

    /** @brief Returns the velocity limit in use. */
    [[nodiscard]] constexpr design::VelocityLimit<T> velocity_limit() const { return {.max = limits_.max_velocity}; }
    /** @brief Returns the acceleration limit in use. */
    [[nodiscard]] constexpr design::AccelerationLimit<T> acceleration_limit() const { return {.max = limits_.max_acceleration}; }
    /** @brief Returns the deceleration limit in use, the acceleration limit where none was given. */
    [[nodiscard]] constexpr design::DecelerationLimit<T> deceleration_limit() const { return {.max = limits_.max_deceleration}; }
    /** @brief Returns the jerk limit in use. */
    [[nodiscard]] constexpr design::JerkLimit<T> jerk_limit() const { return {.max = limits_.max_jerk}; }
    /** @brief Returns the gains in use. */
    [[nodiscard]] constexpr const AxisGains<T>& gains() const { return gains_; }

    /**
     * @brief Replaces the limits given, and keeps the others. The axis comes under a lowered one at the jerk limit.
     *
     * An axis without a DecelerationLimit brakes at its AccelerationLimit, so a new AccelerationLimit is for both.
     *
     * @param opts The limits to replace, as the constructor takes them
     * @return True when they are in force. False, with nothing changed, where one is not positive and finite.
     */
    template<typename... Opts>
    [[nodiscard]] constexpr bool set_limits(const Opts&... opts) {
        const auto  limits = limits_from(limits_, opts...);
        const Steps k{limits, Ts_};
        if (!k.valid(limits)) {
            return false;
        }
        limits_ = limits;
        k_ = k;
        valid_ = gains_.valid();
        return true;
    }

    /** @brief Replaces the gains, false with nothing changed where they are not valid(). */
    [[nodiscard]] constexpr bool set_gains(const AxisGains<T>& gains) {
        if (!gains.valid()) {
            return false;
        }
        gains_ = gains;
        valid_ = k_.valid(limits_);
        return true;
    }

    /** @brief Puts the axis at rest at 0. */
    constexpr void reset() { static_cast<void>(reset(AxisState<T>{})); } // zeros are finite

    /**
     * @brief Puts the axis at a state.
     *
     * @return True when it restarted. False, with nothing changed, for a state that is not finite.
     */
    [[nodiscard]] constexpr bool reset(const AxisState<T>& state) {
        if (!damp::isfinite(state.velocity) || !damp::isfinite(state.acceleration)) {
            return false;
        }
        x_ = state;
        last_jerk_ = T{0};
        override_active_ = false;
        return true;
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Runs one tick toward a target velocity.
     *
     * A target beyond ± the velocity limit is taken as the limit, and one that is not finite holds the axis.
     * @param target Target velocity [LU/s]
     * @return The velocity after the tick
     */
    constexpr T step(T target) { return step(target, damp::array<T, 1>{}, 0); }

    /**
     * @brief Runs one tick toward a target velocity, or under the override that leaves the axis slower.
     *
     * An override is a jerk: a wall, a tip-over guard or a fault ramp asks for one only while it has
     * something to say. Each is tried for this tick, and where one leaves a smaller |velocity| than
     * the target's and the others', it moves the axis, past the target if it must. One that is not
     * finite is passed over.
     *
     * @param target    Target velocity [LU/s]
     * @param overrides Override jerks [LU/s³]
     * @param n         How many of them are in use, at most N
     * @return The velocity after the tick
     */
    template<size_t N>
    constexpr T step(T target, const damp::array<T, N>& overrides, size_t n = N) {
        if (!valid_ || !damp::isfinite(target)) {
            return hold();
        }
        const Approach to = approach(target);
        // At rest the lag's own acceleration dies out with the distance, so there a least one holds; close to
        // any target the axis takes the greatest that still stops on it.
        const T least = (damp::abs(to.target) <= k_.rest) ? gains_.min_deceleration : T{0};
        const T a = (to.distance <= k_.close) ? to.greatest : damp::max(gains_.bandwidth * to.distance, least);
        return select(advance(to, damp::min(a, to.greatest)), overrides, n);
    }

    /**
     * @brief Runs one tick at an acceleration from a generator of your own, and lands on the target.
     *
     * The acceleration is held to the limits and to what still stops on the target, and away from
     * it to what still stops on ± the velocity limit. Within 0.01 % of that limit of the target the axis
     * lands whatever the acceleration is. One that is not finite, or such a target, holds the axis.
     *
     * @param acceleration Wanted acceleration [LU/s²]
     * @param target       Target velocity [LU/s]
     * @return The velocity after the tick
     */
    constexpr T step_acceleration(T acceleration, T target) { return step_acceleration(acceleration, target, damp::array<T, 1>{}, 0); }

    /** @brief Runs step_acceleration with override jerks, as step takes them. */
    template<size_t N>
    constexpr T step_acceleration(T acceleration, T target, const damp::array<T, N>& overrides, size_t n = N) {
        if (!valid_ || !damp::isfinite(target) || !damp::isfinite(acceleration)) {
            return hold();
        }
        const Approach to = approach(target);
        const T        away = greatest(-to.sign, limits_.max_velocity + (to.sign * x_.velocity));
        const T        a = (to.distance <= k_.close) ? to.greatest : (to.sign * acceleration);
        return select(advance(to, damp::clamp(a, -away, to.greatest)), overrides, n);
    }

    /**
     * @brief Runs one tick at a jerk, held to the limits: it stops on ± the velocity limit and on no target.
     *
     * A jerk that is not finite holds the axis.
     * @return The velocity after the tick
     */
    constexpr T step_jerk(T jerk) {
        if (!valid_ || !damp::isfinite(jerk)) {
            return hold();
        }
        override_active_ = false;
        return take(free_step(jerk));
    }

private:
    using Known = detail::jerk_limited_axis_options;

    /** @brief @p limits with those among @p opts in place: another option, or a ColVec, does not compile. */
    template<typename... Opts>
    [[nodiscard]] static constexpr detail::AxisLimits<T> limits_from(const detail::AxisLimits<T>& limits, const Opts&... opts) {
        Known::template check<Opts...>();
        if constexpr (Known::template known<Opts...> && Known::template unique<Opts...>) {
            static_assert(detail::number_limits<Opts...>, "JerkLimitedAxis is one axis, so each of its limits is a number: give each axis its own.");
            if constexpr (detail::number_limits<Opts...>) {
                return detail::limits_with(limits, opts...);
            }
        }
        return limits;
    }

    /** @brief What a tick reads of the limits and the period, computed where they are set. */
    struct Steps {
        T da{};       // the most the acceleration moves in a tick, max_jerk·Ts
        T rate{};     // 1/Ts
        T unload{};   // 8/(da·Ts): of landing_rate's square root
        T crossing{}; // the velocity an axis at max_acceleration covers while it unloads it to 0
        T close{};    // the distance from the target within which the axis lands on it
        T rest{};     // a target this near 0 is 0, to rounding

        constexpr Steps(const detail::AxisLimits<T>& limits, T Ts)
            : da(limits.max_jerk * Ts), rate(T{1} / Ts), unload(T{8} * rate / da), close(static_cast<T>(1e-4) * limits.max_velocity), rest(T{64} * damp::numeric_limits<T>::epsilon() * limits.max_velocity) {
            // The ticks at max_acceleration, max_acceleration − da, … and down to 0, each times Ts.
            const T n = whole(limits.max_acceleration / da);
            crossing = Ts * (n + T{1}) * (limits.max_acceleration - (static_cast<T>(0.5) * da * n));
        }

        /** @brief Whether the limits were in range, and what is stored of them finite. */
        [[nodiscard]] constexpr bool valid(const detail::AxisLimits<T>& limits) const {
            return limits.valid_jerk_limited() && damp::finite_positive(da) && damp::finite_positive(rate) && damp::finite_positive(unload * limits.max_velocity) && damp::finite_positive(crossing);
        }
    };

    /** @brief A target within ±max_velocity, and the way to it. */
    struct Approach {
        T target{};
        T sign{};     // 1 where the target is above the velocity, −1 below
        T distance{}; // to the target, ≥ 0
        T greatest{}; // the greatest acceleration toward it
    };

    /** @brief @p ticks ≥ 0 rounded down. Past 10⁶, a count needs no whole number: one less serves, as the landing rate is the same there. */
    [[nodiscard]] static constexpr T whole(T ticks) {
        constexpr T most{1000000};
        const T     capped = damp::isfinite(ticks) ? damp::clamp(ticks, T{0}, most) : T{0};
        return damp::max(static_cast<T>(static_cast<uint32_t>(capped)), ticks - T{1});
    }

    /**
     * @brief The greatest acceleration one tick may take toward a velocity @p distance ≥ 0 away that still stops on it
     *
     * The stop of the sampled axis, not of the continuous one: from an acceleration a the next ticks take
     * a − h, a − 2h, … to 0, with @f$ h = j_{\max} T_s @f$, so a tick at a and its unload cover
     * @f$ T_s\,((n + 1)a - h\,n(n + 1)/2) @f$ with @f$ n = \lfloor a/h \rfloor @f$. This solves it for a; n is the whole number
     * with @f$ n(n + 1)/2 \le d/(h\,T_s) < (n + 1)(n + 2)/2 @f$, and one off by rounding changes a by its rounding.
     * Where one tick is enough (n = 0) it is d/Ts, at most h, so the tick after is at rest.
     *
     * The continuous rule @f$ \sqrt{2 j_{\max} d} @f$ overshoots by up to a tick of acceleration.
     */
    [[nodiscard]] constexpr T landing_rate(T distance) const {
        constexpr T half = static_cast<T>(0.5);
        const T     n = whole(half * (damp::sqrt(T{1} + (k_.unload * distance)) - T{1}));
        return ((distance * k_.rate) / (n + T{1})) + (half * k_.da * n);
    }

    /**
     * @brief The greatest acceleration in the direction @p sign that stops within @p distance of velocity.
     *
     * Toward zero the axis slows down, under max_deceleration, and away from it speeds up, under
     * max_acceleration. k_.crossing past zero is where a stop would pass zero at max_acceleration, so
     * a stop from the rate of that distance is under it from zero on. Away from zero, and under a
     * max_deceleration below max_acceleration, that distance asks for more than the limit and does nothing.
     */
    [[nodiscard]] constexpr T greatest(T sign, T distance) const {
        const T limit = (sign * x_.velocity >= T{0}) ? limits_.max_acceleration : limits_.max_deceleration;
        return damp::min(limit, landing_rate(damp::min(damp::max(distance, T{0}), damp::abs(x_.velocity) + k_.crossing)));
    }

    [[nodiscard]] constexpr Approach approach(T target) const {
        target = damp::clamp(target, -limits_.max_velocity, limits_.max_velocity);
        const T distance = target - x_.velocity;
        const T sign = (distance < T{0}) ? T{-1} : T{1};
        return {.target = target, .sign = sign, .distance = damp::abs(distance), .greatest = greatest(sign, damp::abs(distance))};
    }

    /** @brief @p velocity held to ±max_velocity where only rounding took it past. */
    [[nodiscard]] constexpr T round_onto_limit(T velocity) const {
        const T    limit = limits_.max_velocity;
        const bool rounding = damp::abs(velocity) - limit <= T{4} * damp::numeric_limits<T>::epsilon() * limit;
        return rounding ? damp::clamp(velocity, -limit, limit) : velocity;
    }

    /**
     * @brief The state a tick from now, the acceleration going to @p wanted (toward the target, negative away from it) as far as the jerk lets it.
     *
     * The axis lands, on the target exactly, on a tick that reaches it at an acceleration the next tick
     * can take to 0 under the jerk limit; the acceleration of that tick is the one that covers it. An
     * axis that comes through faster goes past and comes back. A tick too small for the scalar to add
     * to the velocity moves it by its rounding instead, so an axis near its target never stalls short of it.
     */
    [[nodiscard]] constexpr AxisState<T> advance(const Approach& to, T wanted) const {
        const T epsilon = damp::numeric_limits<T>::epsilon();
        const T ulp = epsilon * (damp::abs(x_.velocity) + damp::abs(to.target)); // the rounding of the distance
        const T a0 = to.sign * x_.acceleration;                                  // every acceleration here is toward the target
        const T a1 = damp::clamp(wanted, a0 - k_.da, a0 + k_.da);
        const T at_rest = damp::clamp(T{0}, a0 - k_.da, a0 + k_.da);
        const T landing = damp::clamp(to.distance * k_.rate, damp::min(a1, T{0}), damp::max(a1, T{0})); // what covers the distance, or a1 an ulp short

        const bool on_target = to.distance <= ulp && damp::abs(at_rest) * Ts_ <= ulp;
        const bool reaches = (a1 * Ts_) - to.distance >= -ulp;
        const bool can_land = damp::abs(landing) <= k_.da && damp::abs(landing - a0) <= k_.da;
        if (on_target || (reaches && can_land)) {
            return {.velocity = to.target, .acceleration = to.sign * (on_target ? at_rest : landing)};
        }
        const T least = (a1 > T{0}) ? damp::min(epsilon * damp::abs(x_.velocity), to.distance) : (a1 * Ts_); // a move the velocity resolves
        return {.velocity = round_onto_limit(x_.velocity + (to.sign * damp::max(a1 * Ts_, least))), .acceleration = to.sign * a1};
    }

    /** @brief The state a tick from now at @p jerk, held to the limits, with no target. */
    [[nodiscard]] constexpr AxisState<T> free_step(T jerk) const {
        const T a1 = x_.acceleration + damp::clamp(jerk * Ts_, -k_.da, k_.da);
        const T sign = (a1 < T{0}) ? T{-1} : T{1};
        const T held = damp::min(sign * a1, greatest(sign, limits_.max_velocity - (sign * x_.velocity)));
        const T a = sign * damp::max(held, (sign * x_.acceleration) - k_.da);
        return {.velocity = round_onto_limit(x_.velocity + (a * Ts_)), .acceleration = a};
    }

    /** @brief Take @p next, or the state of the override that leaves the axis slowest. */
    template<size_t N>
    constexpr T select(AxisState<T> next, const damp::array<T, N>& overrides, size_t n) {
        override_active_ = false;
        for (size_t i = 0; i < damp::min(n, N); ++i) {
            const bool         finite = damp::isfinite(overrides[i]);
            const AxisState<T> other = free_step(finite ? overrides[i] : T{0});
            if (finite && damp::abs(other.velocity) < damp::abs(next.velocity)) {
                next = other;
                override_active_ = true;
            }
        }
        return take(next);
    }

    constexpr T take(const AxisState<T>& next) {
        last_jerk_ = (next.acceleration - x_.acceleration) * k_.rate;
        x_ = next;
        return x_.velocity;
    }

    /** @brief A tick that can't move the axis: its state as it is. */
    constexpr T hold() {
        override_active_ = false;
        last_jerk_ = T{0};
        return x_.velocity;
    }

    AxisState<T>          x_{};
    detail::AxisLimits<T> limits_{};
    AxisGains<T>          gains_{};
    Steps                 k_;
    T                     Ts_{};
    T                     last_jerk_{T{0}};
    bool                  override_active_{false};
    bool                  valid_{false};
};

} // namespace damp::trajectory
