// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file toolbox/conditioning.hpp
 * @brief Shapes command and feedback signals with dead zones, inverse dead zones, an expo curve, a slew-rate limiter, a hysteresis comparator, and an analog range monitor.
 *
 * These blocks are nonlinear: neither filters nor calibration maps. Which one for which job:
 * - catch a broken wire on a 0.5–4.5 V or 4–20 mA input, before the reading is scaled:
 *   `RangeMonitor`, or `classify_range` with no state; two redundant sensors:
 *   `cross_check_analog`;
 * - limit how fast a setpoint or a command moves (a slew-rate limiter, or rate limiter):
 *   `SlewLimiter`, in units per second;
 * - switch on a noisy threshold without chatter: `Hysteresis`;
 * - ignore noise around zero on an operator's stick: `deadband`, `scaled_deadband`, and
 *   `expo`;
 * - overcome an actuator's dead zone (valve overlap, stiction) after the law:
 *   `inverse_deadband`, or its smooth forms `inverse_deadband_soft` and
 *   `inverse_deadband_sine`.
 *
 * The blocks with state tick with the time since their last call, `limiter(target, dt)`
 * in seconds, so they hold their rate at any tick rate and through jitter. Each is
 * `constexpr` and allocation-free, so it runs in an interrupt handler.
 *
 * @par Example
 * @code
 * // A setpoint that ramps at 2 units/s up and 5 units/s down, on while a knob is above 0.6,
 * // off once it falls below 0.4
 * constexpr float    kTs = 0.001f; // [s]
 * SlewLimiter<float> ramp{2.0f, 5.0f};
 * Hysteresis<float>  enable{0.4f, 0.6f};
 *
 * float setpoint(float knob, float target) { // each tick
 *     return ramp(enable(knob) ? target : 0.0f, kTs);
 * }
 * @endcode
 *
 * @see io::AnalogInput, LuGre, LowPass
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"      // damp::abs, damp::copysign, damp::sin, damp::sqrt
#include "damp/toolbox/bounds.hpp" // Bounds

namespace damp {

/**
 * @brief Applies a dead zone over `[lower, upper]`, as Simulink®'s Dead Zone block does.
 *
 * The output is 0 inside the band and the signed distance past the edge outside it
 * (`x − lower` below, `x − upper` above), so it is continuous through both edges. It
 * suppresses noise around neutral (a joystick or a valve command) without a step.
 *
 * @param x     Input.
 * @param lower Lower edge of the dead zone.
 * @param upper Upper edge of the dead zone (`upper ≥ lower`).
 * @return 0 within `[lower, upper]`, else `x − lower` / `x − upper`.
 */
template<typename T>
[[nodiscard]] constexpr T deadband(T x, T lower, T upper) {
    if (x > upper) {
        return x - upper;
    }
    if (x < lower) {
        return x - lower;
    }
    return T{0};
}

/** @brief Applies a symmetric dead zone of half-width @p band, that is `[−band, band]`. */
template<typename T>
[[nodiscard]] constexpr T deadband(T x, T band) {
    return deadband(x, -band, band);
}

/**
 * @brief Adds an offset to a command to overcome a physical dead zone, with separate offsets for negative and positive commands.
 *
 * The dead zone is valve overlap, static friction, or motor stiction. A positive command
 * is boosted by @p upper and a negative one by @p lower (a negative @p lower boosts a
 * negative command in its own direction), so the actuator starts moving. Commands
 * within ±@p threshold give 0, so sensor noise does not cause dither. It compensates
 * for @ref deadband.
 *
 * @param x         Input command.
 * @param lower     Offset added to negative commands (typically ≤ 0).
 * @param upper     Offset added to positive commands (typically ≥ 0).
 * @param threshold Magnitude below which the output is forced to 0 (default 0).
 */
template<typename T>
[[nodiscard]] constexpr T inverse_deadband(T x, T lower, T upper, T threshold = T{0}) {
    if (damp::abs(x) <= threshold) {
        return T{0};
    }
    return x + (x > T{0} ? upper : lower);
}

/** @brief Boosts a command by @p band in its own direction, with no threshold (an inverse dead zone symmetric about 0). */
template<typename T>
[[nodiscard]] constexpr T inverse_deadband(T x, T band) {
    return inverse_deadband(x, -band, band, T{0});
}

/**
 * @brief Returns a smooth sign of @p x, x / √(x²+ε²), in (−1, 1).
 *
 * It is an algebraic soft sign (C∞, no transcendental overflow). As @f$\varepsilon \to 0@f$
 * this approaches @f$\mathrm{sgn}(x)@f$ (an @p eps of 0 gives exactly the hard sign,
 * and `soft_sign(0, 0)` is 0); larger @p eps softens the transition. Evaluated in
 * scaled form so x² never overflows. Used for smooth Coulomb / stiction maps
 * (tanh-like shape).
 *
 * @param x   Input (velocity or command).
 * @param eps Softness scale (same units as @p x); ≥ 0.
 * @return The smooth sign, 0 for `x = 0`.
 */
template<typename T>
[[nodiscard]] constexpr T soft_sign(T x, T eps) {
    const T ax = damp::abs(x);
    const T ae = damp::abs(eps);
    if (ax == T{0}) {
        return T{0};
    }
    if (ax >= ae) {
        const T r = ae / ax; // ≤ 1
        return damp::copysign(T{1} / damp::sqrt(T{1} + (r * r)), x);
    }
    const T r = x / ae; // |r| < 1
    return r / damp::sqrt(T{1} + (r * r));
}

/**
 * @brief Adds a smooth boost to a command to overcome a dead zone, shaped by @ref soft_sign (a tanh-like Coulomb boost).
 *
 * @f[
 *   y = x + b\,\mathrm{soft\_sign}(x,\varepsilon)
 * @f]
 * with optional center hold: @f$|x|\le\mathrm{threshold}\Rightarrow y=0@f$.
 * As @p eps → 0 this matches @ref inverse_deadband (hard ±band). Larger @p eps
 * eases the boost in near zero (less dither, softer breakaway).
 *
 * Apply it on the actuator command after the motion planner, not on the stick.
 *
 * @param x         Desired command (after the planner).
 * @param band      Asymptotic boost magnitude (same units as @p x).
 * @param eps       Softness of the sign (same units as @p x); about 0.01 of the command's scale.
 * @param threshold Magnitude below which output is forced to 0 (default 0).
 * @see soft_sign, inverse_deadband, inverse_deadband_sine
 */
template<typename T>
[[nodiscard]] constexpr T inverse_deadband_soft(T x, T band, T eps, T threshold = T{0}) {
    if (damp::abs(x) <= threshold) {
        return T{0};
    }
    return x + (damp::abs(band) * soft_sign(x, eps));
}

/**
 * @brief Adds a sine-shaped boost to a command to overcome a dead zone, reaching full boost once the command's magnitude is at least the width.
 *
 * @f[
 *   y = x + b\,\sin\bigl(\tfrac{\pi}{2}\,\mathrm{sat}(x/w)\bigr)
 * @f]
 * Offset ramps smoothly for @f$|x| < w@f$ and equals @f$\pm b@f$ outside.
 * Continuous and odd; derivative is continuous at @f$\pm w@f$ in the sin sense
 * (flat slope of the offset at the ends of the ramp).
 *
 * @param x         Desired command.
 * @param band      Full boost once past @p width.
 * @param width     Half-width of the sine ramp (0 = hard step, as @ref inverse_deadband).
 * @param threshold Center hold; the output is 0 when abs(x) ≤ threshold.
 * @see inverse_deadband_soft, inverse_deadband
 */
template<typename T>
[[nodiscard]] constexpr T inverse_deadband_sine(T x, T band, T width, T threshold = T{0}) {
    if (damp::abs(x) <= threshold) {
        return T{0};
    }
    const T w = damp::abs(width);
    const T s = (w > T{0}) ? damp::clamp(x / w, T{-1}, T{1}) : damp::copysign(T{1}, x);
    const T offset = damp::abs(band) * damp::sin(static_cast<T>(0.5) * damp::numbers::pi_v<T> * s);
    return x + offset;
}

/**
 * @brief Applies a center dead zone and rescales the remaining range back to full span.
 *
 * Unlike @ref deadband, which returns the raw distance past the edge, this maps the
 * dead-zone edge to 0 and the input extreme ±1 to ±1, as joysticks and RC
 * transmitters do, so the usable range does not shrink. A dead zone that is not
 * finite or is at least 1 passes nothing (the output is 0).
 *
 * @param x        Normalized input, expected in `[-1, 1]`.
 * @param deadzone Dead-zone half-width as a fraction, 0 up to but not including 1.
 */
template<typename T>
[[nodiscard]] constexpr T scaled_deadband(T x, T deadzone) {
    const T m = damp::abs(x);
    if (m <= deadzone || !damp::isfinite(deadzone) || !(deadzone < T{1})) { // a dead zone of the whole span passes nothing
        return T{0};
    }
    return damp::copysign((m - deadzone) / (T{1} - deadzone), x);
}

/**
 * @brief Applies the response curve `y = (1−k)·x + k·x³` (RC "expo").
 *
 * It softens the response near center for fine control and keeps full authority at
 * the extremes: `k = 0` is linear, `k = 1` is fully cubic. Endpoints (±1) and
 * sign are preserved and the curve is monotonic for `k ∈ [0, 1]`.
 *
 * @param x Normalized input, expected in `[-1, 1]`.
 * @param k Expo factor in `[0, 1]`.
 */
template<typename T>
[[nodiscard]] constexpr T expo(T x, T k) {
    return ((T{1} - k) * x) + (k * x * x * x);
}

/**
 * @brief Limits how fast a value may follow its target.
 *
 * It is a rate limiter: it caps the change per step at `rate·dt`, with separate rising and falling rates, for
 * example to ramp a command on slowly and let it retreat fast. Rates are positive
 * magnitudes in units/second, as an ActuatorRateLimits' are. The default, max(), passes
 * the target through over any dt. The first sample seeds the output to the target, with
 * no start-up ramp. A `dt` that is not finite and positive holds the output.
 *
 * @tparam T Scalar type.
 */
template<typename T = float>
class SlewLimiter {
public:
    /** @brief Constructs a limiter with no rate limit. */
    constexpr SlewLimiter() = default;

    /** @brief Constructs a limiter with the same rate limit @p rate [units/s] rising and falling. */
    constexpr explicit SlewLimiter(T rate) : rate_up_(rate), rate_down_(rate) {}

    /** @brief Constructs a limiter with separate rising and falling rate limits [units/s]. */
    constexpr SlewLimiter(T rate_up, T rate_down) : rate_up_(rate_up), rate_down_(rate_down) {}

    /** @brief Moves the output toward @p target over @p dt seconds and returns it; holds when @p dt is not finite and positive. */
    constexpr T operator()(T target, T dt) {
        if (!init_) {
            y_ = target;
            init_ = true;
            return y_;
        }
        if (!damp::finite_positive(dt)) {
            return y_; // non-positive or non-finite step: hold output (no reverse / NaN rate·dt)
        }
        const T max_up = detail::move_bound(rate_up_, dt); // rate·dt, an unbounded rate left unbounded (no overflow past dt = 1)
        const T max_down = detail::move_bound(rate_down_, dt);
        const T delta = target - y_;
        if (delta > max_up) {
            y_ += max_up;
        } else if (delta < -max_down) {
            y_ -= max_down;
        } else {
            y_ = target;
        }
        return y_;
    }

    /** @brief Returns the current output. */
    [[nodiscard]] constexpr T value() const { return y_; }

    /** @brief Clears the output to 0 and seeds it to the target of the next call. */
    constexpr void reset() {
        y_ = T{0};
        init_ = false;
    }

    /** @brief Sets the output to @p y, so the next call ramps from it (a bumpless start): false, with nothing changed, for one that is not finite. */
    [[nodiscard]] constexpr bool reset(T y) {
        if (!damp::isfinite(y)) {
            return false;
        }
        y_ = y;
        init_ = true;
        return true;
    }

private:
    T    rate_up_{damp::numeric_limits<T>::max()};
    T    rate_down_{damp::numeric_limits<T>::max()};
    T    y_{T{0}};
    bool init_{false};
};

/**
 * @brief Compares a signal with separate on and off thresholds, so noise on a crossing does not chatter the output (a Schmitt trigger).
 *
 * The output becomes true once the input rises above @p high and stays true until it
 * falls below @p low (`low ≤ high`); between the thresholds it holds.
 *
 * @tparam T Scalar type.
 */
template<typename T = float>
class Hysteresis {
public:
    /** @brief Constructs a comparator with both thresholds 0 and the output false. */
    constexpr Hysteresis() = default;

    /**
     * @brief Constructs a comparator with the given thresholds and the output false.
     * @param low  Falling (release) threshold.
     * @param high Rising (trip) threshold.
     */
    constexpr Hysteresis(T low, T high) : low_(low), high_(high) {}

    /** @brief Updates with one sample and returns the output. */
    constexpr bool operator()(T x) {
        if (state_) {
            if (x < low_) {
                state_ = false;
            }
        } else if (x > high_) {
            state_ = true;
        }
        return state_;
    }

    /** @brief Returns the current output. */
    [[nodiscard]] constexpr bool state() const { return state_; }

    /** @brief Sets the output to @p state (false by default). */
    constexpr void reset(bool state = false) { state_ = state; }

private:
    T    low_{0};
    T    high_{0};
    bool state_{false};
};

/**
 * @brief Names the band of an analog input: in span, saturated, or a wire fault.
 *
 * It follows NAMUR NE43 signal-range monitoring: the live-zero margins of a
 * ratiometric (0.5–4.5 V) or 4–20 mA sensor tell a genuine reading from a wire fault.
 */
enum class [[nodiscard]] SignalStatus : uint8_t {
    Valid,      ///< The reading is within the nominal measuring span.
    UnderRange, ///< The reading is below the span but not a wire fault (saturated low).
    OverRange,  ///< The reading is above the span but not a wire fault (saturated high).
    FaultLow,   ///< The reading is below the fault floor: an open circuit or a short to ground.
    FaultHigh,  ///< The reading is above the fault ceiling: a short to supply.
};

/** @brief Returns true only for the in-span status. */
[[nodiscard]] constexpr bool is_valid(SignalStatus s) {
    return s == SignalStatus::Valid;
}

/** @brief Returns true for a wire fault (FaultLow or FaultHigh), which is not a real reading. */
[[nodiscard]] constexpr bool is_fault(SignalStatus s) {
    return s == SignalStatus::FaultLow || s == SignalStatus::FaultHigh;
}

/**
 * @brief Holds the measuring span and the wire-fault limits of an analog input (NAMUR NE43 pattern).
 *
 * Two intervals, the fault band containing the valid span:
 * `fault.lower ≤ valid.lower ≤ valid.upper ≤ fault.upper`. A ratiometric 0.5–4.5 V
 * sensor with NE43-style margins reads
 * `{.valid = {.lower = 0.5f, .upper = 4.5f}, .fault = {.lower = 0.25f, .upper = 4.75f}}`.
 *
 * Both default to the unbounded interval (∓max). An unset `fault` means no wire-fault
 * band: a reading outside `valid` is UnderRange or OverRange, never FaultLow or FaultHigh.
 *
 * @tparam T Scalar type
 */
template<typename T = float>
struct SignalRange {
    Bounds<1, T> valid{}; ///< Nominal measuring span: readings inside it are Valid
    Bounds<1, T> fault{}; ///< Wire-fault limits: readings outside are FaultLow / FaultHigh (default ∓max: none)
};

/**
 * @brief Classifies @p x against the valid span and the wire-fault limits of @p range.
 *
 * The status is FaultLow below `fault.lower`, UnderRange from `fault.lower` up to but
 * not including `valid.lower`, Valid from `valid.lower` to `valid.upper` inclusive,
 * OverRange above `valid.upper` up to `fault.upper` inclusive, and FaultHigh above
 * `fault.upper`. It keeps no state.
 *
 * @code
 * const SignalStatus s =
 *     classify_range(volts, {.valid = {.lower = 0.5f, .upper = 4.5f}, .fault = {.lower = 0.25f, .upper = 4.75f}});
 * @endcode
 */
template<typename T>
constexpr SignalStatus classify_range(T x, const SignalRange<T>& range) {
    if (x < range.fault.lower(0)) {
        return SignalStatus::FaultLow;
    }
    if (x > range.fault.upper(0)) {
        return SignalStatus::FaultHigh;
    }
    if (x < range.valid.lower(0)) {
        return SignalStatus::UnderRange;
    }
    if (x > range.valid.upper(0)) {
        return SignalStatus::OverRange;
    }
    return SignalStatus::Valid;
}

/**
 * @brief Classifies an analog reading as valid, out of range, or a wire fault (NAMUR NE43 pattern).
 *
 * A broken wire (short to ground or supply) is told apart from a real low or high
 * reading, a check to run before scaling a 0.5–4.5 V or 4–20 mA sensor.
 *
 * With a nonzero @p hysteresis the current band is widened by that margin, so a
 * signal hovering on an edge must move `hysteresis` past it to re-classify (no
 * boundary chatter). `hysteresis = 0` (default) is a plain per-call classifier.
 * For time-based fault qualification, compose `faulted()` with a `Debounce`.
 *
 * @code
 * RangeMonitor<float> ai{{.valid = {.lower = 0.5f, .upper = 4.5f}, .fault = {.lower = 0.25f, .upper = 4.75f}}};
 * if (ai.faulted(v)) trip();   // broken wire, not a low reading
 * @endcode
 */
template<typename T = float>
class RangeMonitor {
public:
    /** @brief Constructs a monitor with an unbounded range, which classifies every reading Valid. */
    constexpr RangeMonitor() = default;

    /**
     * @brief Constructs a monitor for a range.
     * @param range      Valid span and wire-fault limits (an unset fault band: no wire faults).
     * @param hysteresis Re-classification margin (≥ 0; 0 = none).
     */
    constexpr explicit RangeMonitor(const SignalRange<T>& range, T hysteresis = T{0})
        : range_(range), hysteresis_(hysteresis) {}

    /** @brief Classifies one sample, applying the hysteresis around the previous status, and returns it. */
    constexpr SignalStatus operator()(T x) {
        // Bias the current band's edges outward by hysteresis_ so leaving it costs an
        // extra margin; entering bands keep their nominal edges.
        SignalRange<T> r = range_;
        switch (status_) {
            case SignalStatus::Valid:
                r.valid.lower(0) -= hysteresis_;
                r.valid.upper(0) += hysteresis_;
                break;
            case SignalStatus::UnderRange:
                r.fault.lower(0) -= hysteresis_;
                r.valid.lower(0) += hysteresis_;
                break;
            case SignalStatus::OverRange:
                r.valid.upper(0) -= hysteresis_;
                r.fault.upper(0) += hysteresis_;
                break;
            case SignalStatus::FaultLow:
                r.fault.lower(0) += hysteresis_;
                break;
            case SignalStatus::FaultHigh:
                r.fault.upper(0) -= hysteresis_;
                break;
        }
        status_ = classify_range(x, r);
        return status_;
    }

    /** @brief Classifies @p x as operator() does and returns true if the status is Valid. */
    constexpr bool valid(T x) { return is_valid((*this)(x)); }
    /** @brief Classifies @p x as operator() does and returns true if the status is a wire fault. */
    constexpr bool faulted(T x) { return is_fault((*this)(x)); }

    /** @brief Returns the status of the last sample. */
    constexpr SignalStatus value() const { return status_; }
    /** @brief Sets the status back to Valid. */
    constexpr void reset() { status_ = SignalStatus::Valid; }

private:
    SignalRange<T> range_{};
    T              hysteresis_{T{0}};
    SignalStatus   status_{SignalStatus::Valid};
};

/**
 * @brief Names how two redundant analog channels relate in engineering units.
 *
 * After each channel is calibrated, the pair is either:
 * - SameSlope — both read the same quantity (@f$ a \approx b @f$), or
 * - OppositeSlope — complementary reads that sum to a known span
 *   (@f$ a + b \approx S @f$, e.g. dual 0–100% sensors wired with opposite slope).
 *
 * Opposite-slope sensors that are already inverted in their AffineCal (so both
 * report the same engineering direction) use SameSlope after calibration.
 */
enum class AnalogCrossMode : uint8_t {
    SameSlope,     ///< The channels read the same quantity, a ≈ b.
    OppositeSlope, ///< The channels sum to the span, a + b ≈ span.
};

/**
 * @brief Names the outcome of comparing two redundant analog channels.
 */
enum class [[nodiscard]] AnalogCrossStatus : uint8_t {
    Agree,        ///< Both channels are usable and within tolerance.
    Disagree,     ///< Both channels are usable but disagree, so no value is given.
    ChannelAOnly, ///< Only A is usable, and the value is A's (degraded).
    ChannelBOnly, ///< Only B is usable, and the value is B's (degraded).
    BothUnusable, ///< neither channel is usable (both have a wire fault)
};

/**
 * @brief Holds the value and the status that @ref cross_check_analog returns.
 *
 * @tparam T Scalar type.
 */
template<typename T = float>
struct [[nodiscard]] AnalogCrossResult {
    T                 value{};                                 ///< The fused or single-channel engineering value, valid when @ref has_value is true.
    bool              has_value{false};                        ///< True if a usable value is provided.
    AnalogCrossStatus status{AnalogCrossStatus::BothUnusable}; ///< The outcome of the comparison.
    SignalStatus      status_a{SignalStatus::Valid};           ///< The range and fault class of channel A.
    SignalStatus      status_b{SignalStatus::Valid};           ///< The range and fault class of channel B.

    /** @brief Returns true if both channels were usable and agreed. */
    [[nodiscard]] constexpr bool agree() const { return status == AnalogCrossStatus::Agree; }
    /** @brief Returns true if only one channel was usable. */
    [[nodiscard]] constexpr bool degraded() const {
        return status == AnalogCrossStatus::ChannelAOnly || status == AnalogCrossStatus::ChannelBOnly;
    }
};

/**
 * @brief Returns true if a channel reading may still be used, in span or saturated.
 *
 * Wire faults are excluded. Over-range and under-range count as usable but saturated
 * for dual-channel voting, where the other channel can still disagree on the value.
 */
[[nodiscard]] constexpr bool is_usable(SignalStatus s) {
    return s == SignalStatus::Valid || s == SignalStatus::UnderRange || s == SignalStatus::OverRange;
}

/**
 * @brief Compares two calibrated readings of redundant sensors and returns their agreed value, or why there is none.
 *
 * Validity is decided first (per-channel @ref SignalStatus); only then is the
 * same-slope or opposite-slope relationship tested. When both channels are usable
 * and agree, the returned value is the average of the two estimates of the
 * quantity: @f$ (a + b)/2 @f$ (same slope) or @f$ (a + (S-b))/2 @f$ (opposite
 * slope). When they disagree,
 * @ref AnalogCrossResult::has_value is false: the mid-point of disagreeing sensors
 * is not a measurement. When only one channel is usable, that channel's
 * value is returned with a degraded status.
 *
 * @param eng_a   Channel A in engineering units (after affine calibration).
 * @param status_a Channel A range/fault class (from @ref RangeMonitor or AnalogInput).
 * @param eng_b   Channel B in engineering units.
 * @param status_b Channel B range/fault class.
 * @param mode    @ref AnalogCrossMode::SameSlope or @ref AnalogCrossMode::OppositeSlope.
 * @param tol     Allowed absolute mismatch, abs(a − b) or abs(a + b − S).
 * @param span    Expected a+b for opposite-slope mode (ignored for same-slope).
 * @return Cross-check result with optional fused value.
 *
 * @code
 * // Two pressure sensors, same slope, 2 bar agreement window
 * auto r = cross_check_analog(p_a, sa, p_b, sb, AnalogCrossMode::SameSlope, 2.0f);
 * if (r.agree()) use(r.value);
 *
 * // Complementary 0–100 % pair (opposite slope after cal): a + b ≈ 100
 * auto r2 = cross_check_analog(pct_a, sa, pct_b, sb, AnalogCrossMode::OppositeSlope, 1.0f, 100.0f);
 * @endcode
 */
template<typename T>
constexpr AnalogCrossResult<T> cross_check_analog(
    T               eng_a,
    SignalStatus    status_a,
    T               eng_b,
    SignalStatus    status_b,
    AnalogCrossMode mode,
    T               tol,
    T               span = T{0}
) {
    const bool a_ok = is_usable(status_a);
    const bool b_ok = is_usable(status_b);

    if (!a_ok && !b_ok) {
        return AnalogCrossResult<T>{
            .status = AnalogCrossStatus::BothUnusable,
            .status_a = status_a,
            .status_b = status_b,
        };
    }
    if (a_ok && !b_ok) {
        return AnalogCrossResult<T>{
            .value = eng_a,
            .has_value = true,
            .status = AnalogCrossStatus::ChannelAOnly,
            .status_a = status_a,
            .status_b = status_b,
        };
    }
    if (!a_ok && b_ok) {
        return AnalogCrossResult<T>{
            .value = eng_b,
            .has_value = true,
            .status = AnalogCrossStatus::ChannelBOnly,
            .status_a = status_a,
            .status_b = status_b,
        };
    }

    // Both usable — test the geometric relationship.
    T mismatch{};
    if (mode == AnalogCrossMode::SameSlope) {
        mismatch = damp::abs(eng_a - eng_b);
    } else {
        mismatch = damp::abs((eng_a + eng_b) - span);
    }

    if (mismatch <= tol) {
        const T value = (mode == AnalogCrossMode::SameSlope)
                          ? ((eng_a + eng_b) * static_cast<T>(0.5))
                          // A and (span − B) both estimate the quantity; average them.
                          : ((eng_a + (span - eng_b)) * static_cast<T>(0.5));
        return AnalogCrossResult<T>{
            .value = value,
            .has_value = true,
            .status = AnalogCrossStatus::Agree,
            .status_a = status_a,
            .status_b = status_b,
        };
    }

    return AnalogCrossResult<T>{
        .has_value = false,
        .status = AnalogCrossStatus::Disagree,
        .status_a = status_a,
        .status_b = status_b,
    };
}

} // namespace damp
