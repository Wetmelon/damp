// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file toolbox/io.hpp
 * @brief Reads analog inputs, operator sticks, and push-buttons, and mixes stick commands into drive outputs, in `damp::io`.
 *
 * These are the input channels a machine wires up, each built from the single blocks
 * of the toolbox (a range monitor, a calibration, a debounce, an edge):
 * - a sensor on an ADC, in volts, mA, or counts: `io::AnalogInput`, which checks the
 *   raw reading for a broken wire, then scales it to units; two redundant sensors that
 *   must agree: `io::RedundantAnalogPair`;
 * - a joystick or an RC stick: `io::AxisInput`, its calibration, center dead zone, and
 *   expo;
 * - a momentary push-button: `io::Button`, debounced, with its press and release edges
 *   and a long press. A maintained switch is a plain `Debounce`, with a `RisingEdge` or
 *   a `FallingEdge` where the change matters;
 * - stick commands into the wheels or tracks of a vehicle (drive mixing):
 *   `io::differential_drive` (tank), `io::iso_c_drive`, `io::h_pattern`, and
 *   `io::steer_map` for two tracks, and `io::holonomic_drive` for four mecanum or omni
 *   wheels.
 *
 * Each channel ticks with its raw reading, `step(raw)`, and the button with the time
 * since its last call, `step(raw, dt)`. Each is `constexpr` and allocation-free.
 *
 * @par Example
 * @code
 * // A mecanum base on a stick's three axes, in 12-bit ADC counts, that moves only while
 * // a button is held down for more than 1 s, debounced for 20 ms
 * constexpr float      kTs = 0.01f;                                    // [s]
 * constexpr auto       kStick = two_point_cal(0.0f, -1.0f, 4095.0f, 1.0f); // counts → [-1, 1]
 * io::AxisInput<float> stick_x{kStick, 0.05f};
 * io::AxisInput<float> stick_y{kStick, 0.05f};
 * io::AxisInput<float> stick_r{kStick, 0.05f, 0.5f}; // rotation: softer near center
 * io::Button<float>    enable{0.02f, 1.0f};
 *
 * io::HolonomicOutput<float> wheels(float x, float y, float r, bool enable_pin) { // each tick
 *     enable.step(enable_pin, kTs);
 *     const auto out = io::holonomic_drive(stick_x.step(x), stick_y.step(y), stick_r.step(r));
 *     return enable.held() ? out : io::HolonomicOutput<float>{};
 * }
 * @endcode
 *
 * @see RangeMonitor, AffineCal, Debounce
 */

#include "damp/toolbox/conditioning.hpp" // RangeMonitor, SignalStatus, is_valid/is_fault
#include "damp/toolbox/logic.hpp"        // Debounce, OnDelayTimer
#include "damp/toolbox/scaling.hpp"      // AffineCal

namespace damp::io {

/**
 * @brief Reads one analog sensor: checks the raw reading against its range and fault bands, then calibrates it to engineering units.
 *
 * The raw value is classified first, because a wire fault is a property of the raw
 * volts or mA, not of the scaled value, and then scaled. `step(raw)` returns the
 * engineering value, and `status()` and `faulted()` report the channel health from
 * the same tick.
 *
 * @code
 * io::AnalogInput<float> level{
 *     two_point_cal(0.5f, 0.0f, 4.5f, 100.0f),   // 0.5–4.5 V → 0–100 %
 *     // NE43 fault bands
 *     RangeMonitor<float>{{.valid = {.lower = 0.5f, .upper = 4.5f}, .fault = {.lower = 0.25f, .upper = 4.75f}}}};
 * float pct = level.step(volts);
 * if (level.faulted()) flag_wire_break();
 * @endcode
 */
template<typename T = float>
class AnalogInput {
public:
    /** @brief Constructs an input with the identity calibration and an unbounded range. */
    constexpr AnalogInput() = default;
    /** @brief Constructs an input from its calibration and its range monitor. */
    constexpr AnalogInput(const AffineCal<T>& cal, const RangeMonitor<T>& monitor)
        : cal_(cal), monitor_(monitor) {}

    /** @brief Validates the raw reading, scales it, stores both results, and returns the engineering value, value(). */
    constexpr T step(T raw) {
        status_ = monitor_(raw);
        value_ = cal_.apply(raw);
        return value_;
    }

    /** @brief Returns the engineering value of the last tick. */
    [[nodiscard]] constexpr T value() const { return value_; }
    /** @brief Returns the range status of the last raw reading. */
    constexpr SignalStatus status() const { return status_; }
    /** @brief Returns true if the last raw reading was within the valid span. */
    [[nodiscard]] constexpr bool valid() const { return is_valid(status_); }
    /** @brief Returns true if the last raw reading was a wire fault. */
    [[nodiscard]] constexpr bool faulted() const { return is_fault(status_); }

private:
    AffineCal<T>    cal_{};
    RangeMonitor<T> monitor_{};
    T               value_{};
    SignalStatus    status_{SignalStatus::Valid};
};

/**
 * @brief Reads two redundant analog sensors and cross-checks them, with the same slope or an opposite slope.
 *
 * Each channel is an AnalogInput (range and fault check on the raw reading, then
 * calibration to engineering units). Each tick steps both channels, and
 * @ref cross_check_analog compares them according to @ref AnalogCrossMode. Use it for
 * redundant pressure, position, or joystick sensors.
 *
 * @code
 * io::RedundantAnalogPair<float> rail{
 *     {two_point_cal(0.5f, 0.f, 4.5f, 250.f),
 *      RangeMonitor<float>{{.valid = {.lower = 0.5f, .upper = 4.5f}, .fault = {.lower = 0.25f, .upper = 4.75f}}}},
 *     {two_point_cal(0.5f, 0.f, 4.5f, 250.f),
 *      RangeMonitor<float>{{.valid = {.lower = 0.5f, .upper = 4.5f}, .fault = {.lower = 0.25f, .upper = 4.75f}}}},
 *     AnalogCrossMode::SameSlope,
 *     5.f}; // 5 bar agreement
 * auto r = rail.step(v_a, v_b);
 * if (r.agree()) set_pressure(r.value);
 * @endcode
 */
template<typename T = float>
class RedundantAnalogPair {
public:
    /** @brief Constructs a pair of default inputs with the same-slope mode and a tolerance of 0. */
    constexpr RedundantAnalogPair() = default;

    /**
     * @brief Constructs a pair from its two channels and the cross-check.
     * @param channel_a Channel A.
     * @param channel_b Channel B.
     * @param mode      Same slope or opposite slope.
     * @param tol       Allowed absolute mismatch, in engineering units.
     * @param span      Expected a + b for the opposite-slope mode (ignored for the same slope).
     */
    constexpr RedundantAnalogPair(
        AnalogInput<T>  channel_a,
        AnalogInput<T>  channel_b,
        AnalogCrossMode mode,
        T               tol,
        T               span = T{0}
    )
        : a_(channel_a), b_(channel_b), mode_(mode), tol_(tol), span_(span) {}

    /** @brief Steps both channels with their raw readings and returns the cross-check result, last(). */
    constexpr AnalogCrossResult<T> step(T raw_a, T raw_b) {
        static_cast<void>(a_.step(raw_a));
        static_cast<void>(b_.step(raw_b));
        last_ = cross_check_analog(a_.value(), a_.status(), b_.value(), b_.status(), mode_, tol_, span_);
        return last_;
    }

    /** @brief Returns the cross-check result of the last tick. */
    [[nodiscard]] constexpr const AnalogCrossResult<T>& last() const { return last_; }
    /** @brief Returns channel A. */
    [[nodiscard]] constexpr const AnalogInput<T>& channel_a() const { return a_; }
    /** @brief Returns channel B. */
    [[nodiscard]] constexpr const AnalogInput<T>& channel_b() const { return b_; }

private:
    AnalogInput<T>       a_{};
    AnalogInput<T>       b_{};
    AnalogCrossMode      mode_{AnalogCrossMode::SameSlope};
    T                    tol_{};
    T                    span_{};
    AnalogCrossResult<T> last_{};
};

/**
 * @brief Shapes a joystick or RC stick reading into a command.
 *
 * Where AnalogInput validates a sensor, this shapes an operator input. Each `step(raw)`
 * runs four stages. The calibration `cal.apply(raw)` takes the raw counts or volts to
 * about `[-1, 1]`, and the result is clamped to that range before shaping.
 * `scaled_deadband(·, dz)` ignores slop around center and keeps the full range.
 * `expo(·, k)` softens the response near center for fine control. The result is
 * multiplied by the scale, with its sign reversed if inverted, to the actuator command
 * range.
 *
 * @code
 * io::AxisInput<float> steer{
 *     two_point_cal(0.0f, -1.0f, 4095.0f, 1.0f), // 12-bit ADC → [-1, 1]
 *     0.05f,   // 5% center dead zone
 *     0.6f,    // expo
 *     1.0f};   // output scale
 * float cmd = steer.step(adc);
 * @endcode
 */
template<typename T = float>
class AxisInput {
public:
    /** @brief Constructs an axis with the identity calibration, no dead zone, a linear response, and a scale of 1. */
    constexpr AxisInput() = default;
    /**
     * @brief Constructs an axis from its calibration and shaping.
     * @param cal      Calibration from the raw reading to about `[-1, 1]`.
     * @param deadzone Center dead zone as a fraction, 0 up to but not including 1 (see @ref scaled_deadband).
     * @param expo_k   Expo factor in `[0, 1]` (see @ref expo).
     * @param scale    Output scale.
     * @param invert   True to reverse the sign of the output.
     */
    constexpr AxisInput(const AffineCal<T>& cal, T deadzone = T{0}, T expo_k = T{0}, T scale = T{1}, bool invert = false)
        : cal_(cal), deadzone_(deadzone), expo_k_(expo_k), scale_(scale), invert_(invert) {}

    /** @brief Runs the raw reading through the chain and returns the command, value(). */
    constexpr T step(T raw) {
        T x = damp::clamp(cal_.apply(raw), T{-1}, T{1}); // normalize, guard cal overshoot
        x = scaled_deadband(x, deadzone_);
        x = expo(x, expo_k_);
        if (invert_) {
            x = -x;
        }
        value_ = scale_ * x;
        return value_;
    }

    /** @brief Returns the command of the last tick. */
    [[nodiscard]] constexpr T value() const { return value_; }

    /** @brief Sets the center dead zone, a fraction from 0 up to but not including 1. */
    constexpr void set_deadzone(T deadzone) { deadzone_ = deadzone; }
    /** @brief Sets the expo factor, in `[0, 1]`. */
    constexpr void set_expo(T expo_k) { expo_k_ = expo_k; }
    /** @brief Sets the output scale. */
    constexpr void set_scale(T scale) { scale_ = scale; }
    /** @brief Sets whether the output sign is reversed. */
    constexpr void set_invert(bool invert) { invert_ = invert; }
    /** @brief Returns the center dead zone. */
    [[nodiscard]] constexpr T deadzone() const { return deadzone_; }
    /** @brief Returns the expo factor. */
    [[nodiscard]] constexpr T expo_k() const { return expo_k_; }
    /** @brief Returns the output scale. */
    [[nodiscard]] constexpr T scale() const { return scale_; }
    /** @brief Returns true if the output sign is reversed. */
    [[nodiscard]] constexpr bool invert() const { return invert_; }

private:
    AffineCal<T> cal_{};
    T            deadzone_{T{0}};
    T            expo_k_{T{0}};
    T            scale_{T{1}};
    bool         invert_{false};
    T            value_{T{0}};
};

/**
 * @brief Debounces a momentary push-button and reports its press and release edges and a long press.
 *
 * `down()` is the debounced level; `pressed()`/`released()` are one-tick edges;
 * `held()` is true once the button has been down continuously past the hold
 * time. A zero hold time (default) makes `held()` track `down()`.
 *
 * @tparam T time type (float seconds, or integral with `dt = 1` for ticks).
 */
template<typename T = float>
class Button {
public:
    /** @brief Constructs a button with no debounce time and no hold time. */
    constexpr Button() = default;
    /** @brief Constructs a button with the given debounce time and hold time, in the units of the step's dt. */
    constexpr explicit Button(T debounce_time, T hold_time = T{0})
        : db_(debounce_time), hold_(hold_time) {}

    /** @brief Updates the button with the raw electrical state and the elapsed time @p dt. */
    constexpr void step(bool raw, T dt) {
        const bool s = db_(raw, dt);
        pressed_ = s && !prev_;
        released_ = !s && prev_;
        prev_ = s;
        held_ = hold_(s, dt);
    }

    /** @brief Returns the debounced level. */
    [[nodiscard]] constexpr bool down() const { return prev_; }
    /** @brief Returns true for one tick on a press. */
    [[nodiscard]] constexpr bool pressed() const { return pressed_; }
    /** @brief Returns true for one tick on a release. */
    [[nodiscard]] constexpr bool released() const { return released_; }
    /** @brief Returns true while the button has been down past the hold time. */
    [[nodiscard]] constexpr bool held() const { return held_; }

    /** @brief Clears the debounce, the hold timer, and every output. */
    constexpr void reset() {
        db_.reset();
        hold_.reset();
        prev_ = pressed_ = released_ = held_ = false;
    }

private:
    Debounce<T>     db_{};
    OnDelayTimer<T> hold_{};
    bool            prev_{false};
    bool            pressed_{false};
    bool            released_{false};
    bool            held_{false};
};

/**
 * @brief Holds the left and right commands of a two-track drive.
 */
template<typename T = float>
struct DrivePair {
    T left{};  ///< Left track command.
    T right{}; ///< Right track command.
};

/**
 * @brief Mixes a throttle and a turn command into left and right track commands, as a differential (tank) drive does.
 *
 * The mixing is
 * @f[ \text{left} = v + \omega,\qquad \text{right} = v - \omega @f]
 * with anti-clip normalization: if either wheel command would exceed
 * @f$[-1, 1]@f$, both are scaled down by the overshoot so the turn/throttle
 * *ratio* is preserved instead of clamping one wheel, which would distort the
 * commanded curvature. Inputs are expected in @f$[-1, 1]@f$ (for example from
 * @ref AxisInput). It is also the ISO-S (speed-summed) travel stick and the
 * single-stick arcade mixer (steer axis → @p turn, throttle axis → @p throttle):
 * the turn is a fixed track difference, so a turn at zero throttle spins in place.
 * @ref iso_c_drive makes the turn scale with the throttle instead.
 *
 * @param throttle forward/back command in [-1, 1]
 * @param turn     turn-rate command in [-1, 1] (positive → turn one way)
 *
 * @code
 * auto [l, r] = io::differential_drive(0.8f, 0.5f); // preserves 0.8:0.5 split
 * @endcode
 */
template<typename T>
[[nodiscard]] constexpr DrivePair<T> differential_drive(T throttle, T turn) {
    T       left = throttle + turn;
    T       right = throttle - turn;
    const T peak = damp::max(damp::abs(left), damp::abs(right));
    if (peak > T{1}) {
        left /= peak;
        right /= peak;
    }
    return {left, right};
}

/**
 * @brief Passes each lever of a two-lever (H-pattern) drive to its own track, with no mixing.
 *
 * Each stick drives its own track directly: both forward goes straight, a split spins
 * in place, as on a dozer or skid-steer. Each lever is clamped to @f$[-1, 1]@f$.
 *
 * @param left_lever  left-track command in [-1, 1]
 * @param right_lever right-track command in [-1, 1]
 */
template<typename T>
[[nodiscard]] constexpr DrivePair<T> h_pattern(T left_lever, T right_lever) {
    return {damp::clamp(left_lever, T{-1}, T{1}), damp::clamp(right_lever, T{-1}, T{1})};
}

/**
 * @brief Mixes a throttle and a curvature command into left and right track commands, as the ISO-C single-stick travel control does.
 *
 * The steer axis commands a curvature, not a fixed track difference, so the turn
 * scales with the throttle:
 * @f[ \text{left} = v\,(1+\omega),\qquad \text{right} = v\,(1-\omega), @f]
 * so @f$\omega@f$ sets the turn radius (full steer pivots about the inner
 * track) and there is no spin in place at zero throttle. The anti-clip
 * normalization is that of @ref differential_drive. Use it for travel and road driving,
 * where the zero-speed spin of ISO-S is undesirable.
 *
 * @param throttle forward/back command in [-1, 1]
 * @param turn     curvature command in [-1, 1]
 */
template<typename T>
[[nodiscard]] constexpr DrivePair<T> iso_c_drive(T throttle, T turn) {
    T       left = throttle * (T{1} + turn);
    T       right = throttle * (T{1} - turn);
    const T peak = damp::max(damp::abs(left), damp::abs(right));
    if (peak > T{1}) {
        left /= peak;
        right /= peak;
    }
    return {left, right};
}

/**
 * @brief Mixes a throttle and a turn command into track commands through a steering curve you supply.
 *
 * Where @ref differential_drive and @ref iso_c_drive fix the surface in closed form,
 * this reads the inner-track command from a 2-D curve over
 * @f$(|throttle|, |turn|)@f$: the outer track runs at the commanded throttle,
 * the inner track takes the curve value, the sign of `turn` picks which side is
 * inner, and the sign of `throttle` sets travel direction (car-like in reverse,
 * as in @ref iso_c_drive). It expresses geometries neither closed form can, for
 * example pivoting about the inner track at low speed and holding a fixed inner-track
 * ratio at high speed (a 3×3 `Lut2D` calibration).
 *
 * @p inner_curve is any callable @f$(|throttle|, |turn|) \to@f$ inner-track
 * command, so the interpolation is your choice: a bilinear @ref Lut2D, a spline, or
 * a closed-form lambda. Outputs are clamped to
 * @f$[-1, 1]@f$ to guard a mis-authored table.
 *
 * @param inner_curve inner-track response surface, indexed by the magnitudes of throttle and turn
 * @param throttle    forward/back command in [-1, 1]
 * @param turn        steer command in [-1, 1]
 *
 * @code
 * // Pivot at half throttle, inner track holds 0.5 at full throttle.
 * Lut2D<3, 3, float> inner{{0,0.5f,1}, {0,0.5f,1},
 *     {{0,0,0}, {0.5f,0.25f,0}, {1,0.75f,0.5f}}};
 * auto [l, r] = io::steer_map(inner, throttle, turn);
 * @endcode
 */
template<typename Surface, typename T>
[[nodiscard]] constexpr DrivePair<T> steer_map(const Surface& inner_curve, T throttle, T turn) {
    const T sign = (throttle < T{0}) ? T{-1} : T{1};
    const T outer = damp::clamp(throttle, T{-1}, T{1});
    const T inner = damp::clamp(sign * inner_curve(damp::abs(throttle), damp::abs(turn)), T{-1}, T{1});
    return (turn < T{0}) ? DrivePair<T>{inner, outer} : DrivePair<T>{outer, inner};
}

/**
 * @brief Holds the four wheel commands of a mecanum or omni drive in the X configuration.
 */
template<typename T = float>
struct HolonomicOutput {
    T front_left{};  ///< Front-left wheel command.
    T front_right{}; ///< Front-right wheel command.
    T rear_left{};   ///< Rear-left wheel command.
    T rear_right{};  ///< Rear-right wheel command.
};

/**
 * @brief Mixes a body-frame velocity command into the four wheel commands of a mecanum or omni drive.
 *
 * The mixing is:
 * @f[
 *   \begin{aligned}
 *   \text{FL} &= y + x + \omega, & \text{FR} &= y - x - \omega, \\
 *   \text{RL} &= y - x + \omega, & \text{RR} &= y + x - \omega,
 *   \end{aligned}
 * @f]
 * where @f$y@f$ is forward, @f$x@f$ is strafe-right, and @f$\omega@f$ is yaw. The
 * @f$\pm x@f$ handedness follows the diagonal (X) roller pattern (`FL, RR` one lay;
 * `FR, RL` the other), the only pattern that strafes; a left/right split would
 * spin instead. Mecanum-H and omni-X reduce to this same law.
 *
 * Anti-clip normalization scales all four wheels by the common overshoot so the
 * translation/rotation blend is preserved when a combined command saturates. Pure
 * forward, strafe, or yaw inputs give the canonical holonomic wheel patterns.
 *
 * @param x        strafe-right command in [-1, 1]
 * @param y        forward command in [-1, 1]
 * @param rotation yaw command in [-1, 1]
 */
template<typename T>
[[nodiscard]] constexpr HolonomicOutput<T> holonomic_drive(T x, T y, T rotation) {
    T fl = y + x + rotation;
    T fr = y - x - rotation;
    T rl = y - x + rotation;
    T rr = y + x - rotation;

    const T peak = damp::max({damp::abs(fl), damp::abs(fr), damp::abs(rl), damp::abs(rr)});
    if (peak > T{1}) {
        fl /= peak;
        fr /= peak;
        rl /= peak;
        rr /= peak;
    }

    return {fl, fr, rl, rr};
}

} // namespace damp::io
