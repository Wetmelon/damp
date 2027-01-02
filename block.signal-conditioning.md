# Signal conditioning

Shapes command and feedback signals with dead zones, inverse dead zones, an expo curve, a slew-rate limiter, a hysteresis comparator, and an analog range monitor.

Header <damp/toolbox/conditioning.hpp>, Category Embedded toolbox

## Overview

These blocks are nonlinear: neither filters nor calibration maps. Which one for which job:

- catch a broken wire on a 0.5–4.5 V or 4–20 mA input, before the reading is scaled: `RangeMonitor`, or `classify_range` with no state; two redundant sensors: `cross_check_analog`;

- limit how fast a setpoint or a command moves (a slew-rate limiter, or rate limiter): `SlewLimiter`, in units per second;

- switch on a noisy threshold without chatter: `Hysteresis`;

- ignore noise around zero on an operator's stick: `deadband`, `scaled_deadband`, and `expo`;

- overcome an actuator's dead zone (valve overlap, stiction) after the law: `inverse_deadband`, or its smooth forms `inverse_deadband_soft` and `inverse_deadband_sine`.

The blocks with state tick with the time since their last call, `limiter(target, dt)` in seconds, so they hold their rate at any tick rate and through jitter. Each is `constexpr` and allocation-free, so it runs in an interrupt handler.

#### Example

```cpp
// A setpoint that ramps at 2 units/s up and 5 units/s down, on while a knob is above 0.6,
// off once it falls below 0.4
constexpr float    kTs = 0.001f; // [s]
SlewLimiter<float> ramp{2.0f, 5.0f};
Hysteresis<float>  enable{0.4f, 0.6f};

float setpoint(float knob, float target) { // each tick
    return ramp(enable(knob) ? target : 0.0f, kTs);
}
```

## SlewLimiter

Limits how fast a value may follow its target.

It is a rate limiter: it caps the change per step at `rate·dt`, with separate rising and falling rates, for example to ramp a command on slowly and let it retreat fast. Rates are positive magnitudes in units/second, as an `ActuatorRateLimits`' are. The default, `max()`, passes the target through over any dt. The first sample seeds the output to the target, with no start-up ramp. A `dt` that is not finite and positive holds the output.

- `SlewLimiter();`: Constructs a limiter with no rate limit.

```cpp
constexpr SlewLimiter();
```

- `SlewLimiter(rate);`: Constructs a limiter with the same rate limit `rate` [units/s] rising and falling.

```cpp
constexpr SlewLimiter(T rate);
```

- `SlewLimiter(rate_up, rate_down);`: Constructs a limiter with separate rising and falling rate limits [units/s].

```cpp
constexpr SlewLimiter(T rate_up, T rate_down);
```

- `operator()(target, dt);`: Moves the output toward `target` over `dt` seconds and returns it; holds when `dt` is not finite and positive.

```cpp
constexpr T operator()(T target, T dt);
```

- `value();`: Returns the current output.

```cpp
constexpr T value() const;
```

- `reset();`: Clears the output to 0 and seeds it to the target of the next call.

```cpp
constexpr void reset();
```

- `reset(y);`: Sets the output to `y`, so the next call ramps from it (a bumpless start): false, with nothing changed, for one that is not finite.

```cpp
constexpr bool reset(T y);
```

## Hysteresis

Compares a signal with separate on and off thresholds, so noise on a crossing does not chatter the output (a Schmitt trigger).

The output becomes true once the input rises above `high` and stays true until it falls below `low` (`low ≤ high`); between the thresholds it holds.

- `Hysteresis();`: Constructs a comparator with both thresholds 0 and the output false.

```cpp
constexpr Hysteresis();
```

- `Hysteresis(low, high);`: Constructs a comparator with the given thresholds and the output false.

```cpp
constexpr Hysteresis(T low, T high);
```

| Argument | Meaning |
| --- | --- |
| `low` | Falling (release) threshold. |
| `high` | Rising (trip) threshold. |

- `operator()(x);`: Updates with one sample and returns the output.

```cpp
constexpr bool operator()(T x);
```

- `state();`: Returns the current output.

```cpp
constexpr bool state() const;
```

- `reset(state);`: Sets the output to `state` (false by default).

```cpp
constexpr void reset(bool state = false);
```

## SignalRange

Holds the measuring span and the wire-fault limits of an analog input (NAMUR NE43 pattern).

Two intervals, the fault band containing the valid span: `fault.lower ≤ valid.lower ≤ valid.upper ≤ fault.upper`. A ratiometric 0.5–4.5 V sensor with NE43-style margins reads `{.valid = {.lower = 0.5f, .upper = 4.5f}, .fault = {.lower = 0.25f, .upper = 4.75f}}`.

Both default to the unbounded interval (∓max). An unset `fault` means no wire-fault band: a reading outside `valid` is `UnderRange` or `OverRange`, never `FaultLow` or `FaultHigh`.

| Field | Type | Meaning |
| --- | --- | --- |
| `valid` | `Bounds<1, T>` | Nominal measuring span: readings inside it are Valid. |
| `fault` | `Bounds<1, T>` | Wire-fault limits: readings outside are `FaultLow` / `FaultHigh` (default ∓max: none). |

## RangeMonitor

Classifies an analog reading as valid, out of range, or a wire fault (NAMUR NE43 pattern).

A broken wire (short to ground or supply) is told apart from a real low or high reading, a check to run before scaling a 0.5–4.5 V or 4–20 mA sensor.

With a nonzero `hysteresis` the current band is widened by that margin, so a signal hovering on an edge must move `hysteresis` past it to re-classify (no boundary chatter). `hysteresis = 0` (default) is a plain per-call classifier. For time-based fault qualification, compose `faulted()` with a `Debounce`.

```cpp
RangeMonitor<float> ai{{.valid = {.lower = 0.5f, .upper = 4.5f}, .fault = {.lower = 0.25f, .upper = 4.75f}}};
if (ai.faulted(v)) trip();   // broken wire, not a low reading
```

- `RangeMonitor();`: Constructs a monitor with an unbounded range, which classifies every reading Valid.

```cpp
constexpr RangeMonitor();
```

- `RangeMonitor(range, hysteresis);`: Constructs a monitor for a range.

```cpp
constexpr RangeMonitor(const SignalRange<T>& range, T hysteresis = T{0});
```

| Argument | Meaning |
| --- | --- |
| `range` | Valid span and wire-fault limits (an unset fault band: no wire faults). |
| `hysteresis` | Re-classification margin (≥ 0; 0 = none). |

- `operator()(x);`: Classifies one sample, applying the hysteresis around the previous status, and returns it.

```cpp
constexpr SignalStatus operator()(T x);
```

- `valid(x);`: Classifies `x` as `operator()` does and returns true if the status is Valid.

```cpp
constexpr bool valid(T x);
```

- `faulted(x);`: Classifies `x` as `operator()` does and returns true if the status is a wire fault.

```cpp
constexpr bool faulted(T x);
```

- `value();`: Returns the status of the last sample.

```cpp
constexpr SignalStatus value() const;
```

- `reset();`: Sets the status back to Valid.

```cpp
constexpr void reset();
```

## AnalogCrossResult

Holds the value and the status that `cross_check_analog` returns.

| Field | Type | Meaning |
| --- | --- | --- |
| `value` | `T` | The fused or single-channel engineering value, valid when `has_value` is true. |
| `has_value` | `bool` | True if a usable value is provided. |
| `status` | `AnalogCrossStatus` | The outcome of the comparison. |
| `status_a` | `SignalStatus` | The range and fault class of channel A. |
| `status_b` | `SignalStatus` | The range and fault class of channel B. |

- `agree();`: Returns true if both channels were usable and agreed.

```cpp
constexpr bool agree() const;
```

- `degraded();`: Returns true if only one channel was usable.

```cpp
constexpr bool degraded() const;
```

## SignalStatus

Names the band of an analog input: in span, saturated, or a wire fault.

| Value | Meaning |
| --- | --- |
| `Valid` | The reading is within the nominal measuring span. |
| `UnderRange` | The reading is below the span but not a wire fault (saturated low). |
| `OverRange` | The reading is above the span but not a wire fault (saturated high). |
| `FaultLow` | The reading is below the fault floor: an open circuit or a short to ground. |
| `FaultHigh` | The reading is above the fault ceiling: a short to supply. |

## AnalogCrossMode

Names how two redundant analog channels relate in engineering units.

| Value | Meaning |
| --- | --- |
| `SameSlope` | The channels read the same quantity, a ≈ b. |
| `OppositeSlope` | The channels sum to the span, a + b ≈ span. |

## AnalogCrossStatus

Names the outcome of comparing two redundant analog channels.

| Value | Meaning |
| --- | --- |
| `Agree` | Both channels are usable and within tolerance. |
| `Disagree` | Both channels are usable but disagree, so no value is given. |
| `ChannelAOnly` | Only A is usable, and the value is A's (degraded). |
| `ChannelBOnly` | Only B is usable, and the value is B's (degraded). |
| `BothUnusable` | neither channel is usable (both have a wire fault). |

## Functions

- `deadband(x, lower, upper);`: Applies a dead zone over `[lower, upper]`, as Simulink®'s Dead Zone block does.

```cpp
template<typename T>
constexpr T deadband(T x, T lower, T upper);
```

The output is 0 inside the band and the signed distance past the edge outside it (`x − lower` below, `x − upper` above), so it is continuous through both edges. It suppresses noise around neutral (a joystick or a valve command) without a step.

| Argument | Meaning |
| --- | --- |
| `x` | Input. |
| `lower` | Lower edge of the dead zone. |
| `upper` | Upper edge of the dead zone (`upper ≥ lower`). |

Returns: 0 within `[lower, upper]`, else `x − lower` / `x − upper`.

- `deadband(x, band);`: Applies a symmetric dead zone of half-width `band`, that is `[−band, band]`.

```cpp
template<typename T>
constexpr T deadband(T x, T band);
```

- `inverse_deadband(x, lower, upper, threshold);`: Adds an offset to a command to overcome a physical dead zone, with separate offsets for negative and positive commands.

```cpp
template<typename T>
constexpr T inverse_deadband(T x, T lower, T upper, T threshold = T{0});
```

The dead zone is valve overlap, static friction, or motor stiction. A positive command is boosted by `upper` and a negative one by `lower` (a negative `lower` boosts a negative command in its own direction), so the actuator starts moving. Commands within ±`threshold` give 0, so sensor noise does not cause dither. It compensates for `deadband`.

| Argument | Meaning |
| --- | --- |
| `x` | Input command. |
| `lower` | Offset added to negative commands (typically ≤ 0). |
| `upper` | Offset added to positive commands (typically ≥ 0). |
| `threshold` | Magnitude below which the output is forced to 0 (default 0). |

- `inverse_deadband(x, band);`: Boosts a command by `band` in its own direction, with no threshold (an inverse dead zone symmetric about 0).

```cpp
template<typename T>
constexpr T inverse_deadband(T x, T band);
```

- `soft_sign(x, eps);`: Returns a smooth sign of `x`, x / √(x²+ε²), in (−1, 1).

```cpp
template<typename T>
constexpr T soft_sign(T x, T eps);
```

It is an algebraic soft sign (C∞, no transcendental overflow). As $\varepsilon \to 0$ this approaches $\mathrm{sgn}(x)$ (an `eps` of 0 gives exactly the hard sign, and `soft_sign(0, 0)` is 0); larger `eps` softens the transition. Evaluated in scaled form so x² never overflows. Used for smooth Coulomb / stiction maps (tanh-like shape).

| Argument | Meaning |
| --- | --- |
| `x` | Input (velocity or command). |
| `eps` | Softness scale (same units as `x`); ≥ 0. |

Returns: The smooth sign, 0 for `x = 0`.

- `inverse_deadband_soft(x, band, eps, threshold);`: Adds a smooth boost to a command to overcome a dead zone, shaped by `soft_sign` (a tanh-like Coulomb boost).

```cpp
template<typename T>
constexpr T inverse_deadband_soft(T x, T band, T eps, T threshold = T{0});
```

$$
y = x + b\,\mathrm{soft\_sign}(x,\varepsilon)
$$

with optional center hold: $|x|\le\mathrm{threshold}\Rightarrow y=0$. As `eps` → 0 this matches `inverse_deadband` (hard ±band). Larger `eps` eases the boost in near zero (less dither, softer breakaway).

Apply it on the actuator command after the motion planner, not on the stick.

| Argument | Meaning |
| --- | --- |
| `x` | Desired command (after the planner). |
| `band` | Asymptotic boost magnitude (same units as `x`). |
| `eps` | Softness of the sign (same units as `x`); about 0.01 of the command's scale. |
| `threshold` | Magnitude below which output is forced to 0 (default 0). |

#### See also

- `soft_sign`, `inverse_deadband`, `inverse_deadband_sine`

- `inverse_deadband_sine(x, band, width, threshold);`: Adds a sine-shaped boost to a command to overcome a dead zone, reaching full boost once the command's magnitude is at least the width.

```cpp
template<typename T>
constexpr T inverse_deadband_sine(T x, T band, T width, T threshold = T{0});
```

$$
y = x + b\,\sin\bigl(\tfrac{\pi}{2}\,\mathrm{sat}(x/w)\bigr)
$$

Offset ramps smoothly for $|x| < w$ and equals $\pm b$ outside. Continuous and odd; derivative is continuous at $\pm w$ in the sin sense (flat slope of the offset at the ends of the ramp).

| Argument | Meaning |
| --- | --- |
| `x` | Desired command. |
| `band` | Full boost once past `width`. |
| `width` | Half-width of the sine ramp (0 = hard step, as `inverse_deadband`). |
| `threshold` | Center hold; the output is 0 when abs(x) ≤ threshold. |

#### See also

- `inverse_deadband_soft`, `inverse_deadband`

- `scaled_deadband(x, deadzone);`: Applies a center dead zone and rescales the remaining range back to full span.

```cpp
template<typename T>
constexpr T scaled_deadband(T x, T deadzone);
```

Unlike `deadband`, which returns the raw distance past the edge, this maps the dead-zone edge to 0 and the input extreme ±1 to ±1, as joysticks and RC transmitters do, so the usable range does not shrink. A dead zone that is not finite or is at least 1 passes nothing (the output is 0).

| Argument | Meaning |
| --- | --- |
| `x` | Normalized input, expected in `[-1, 1]`. |
| `deadzone` | Dead-zone half-width as a fraction, 0 up to but not including 1. |

- `expo(x, k);`: Applies the response curve `y = (1−k)·x + k·x³` (RC "expo").

```cpp
template<typename T>
constexpr T expo(T x, T k);
```

It softens the response near center for fine control and keeps full authority at the extremes: `k = 0` is linear, `k = 1` is fully cubic. Endpoints (±1) and sign are preserved and the curve is monotonic for `k ∈ [0, 1]`.

| Argument | Meaning |
| --- | --- |
| `x` | Normalized input, expected in `[-1, 1]`. |
| `k` | Expo factor in `[0, 1]`. |

- `is_valid(s);`: Returns true only for the in-span status.

```cpp
constexpr bool is_valid(SignalStatus s);
```

- `is_fault(s);`: Returns true for a wire fault (`FaultLow` or `FaultHigh`), which is not a real reading.

```cpp
constexpr bool is_fault(SignalStatus s);
```

- `classify_range(x, range);`: Classifies `x` against the valid span and the wire-fault limits of `range`.

```cpp
template<typename T>
constexpr SignalStatus classify_range(T x, const SignalRange<T>& range);
```

The status is `FaultLow` below `fault.lower`, `UnderRange` from `fault.lower` up to but not including `valid.lower`, Valid from `valid.lower` to `valid.upper` inclusive, `OverRange` above `valid.upper` up to `fault.upper` inclusive, and `FaultHigh` above `fault.upper`. It keeps no state.

```cpp
const SignalStatus s =
    classify_range(volts, {.valid = {.lower = 0.5f, .upper = 4.5f}, .fault = {.lower = 0.25f, .upper = 4.75f}});
```

- `is_usable(s);`: Returns true if a channel reading may still be used, in span or saturated.

```cpp
constexpr bool is_usable(SignalStatus s);
```

Wire faults are excluded. Over-range and under-range count as usable but saturated for dual-channel voting, where the other channel can still disagree on the value.

- `cross_check_analog(eng_a, status_a, eng_b, status_b, mode, tol, span);`: Compares two calibrated readings of redundant sensors and returns their agreed value, or why there is none.

```cpp
template<typename T>
constexpr AnalogCrossResult<T> cross_check_analog(
    T eng_a,
    SignalStatus status_a,
    T eng_b,
    SignalStatus status_b,
    AnalogCrossMode mode,
    T tol,
    T span = T{0});
```

Validity is decided first (per-channel `SignalStatus`); only then is the same-slope or opposite-slope relationship tested. When both channels are usable and agree, the returned value is the average of the two estimates of the quantity: $(a + b)/2$ (same slope) or $(a + (S-b))/2$ (opposite slope). When they disagree, `AnalogCrossResult::has_value` is false: the mid-point of disagreeing sensors is not a measurement. When only one channel is usable, that channel's value is returned with a degraded status.

```cpp
// Two pressure sensors, same slope, 2 bar agreement window
auto r = cross_check_analog(p_a, sa, p_b, sb, AnalogCrossMode::SameSlope, 2.0f);
if (r.agree()) use(r.value);

// Complementary 0–100 % pair (opposite slope after cal): a + b ≈ 100
auto r2 = cross_check_analog(pct_a, sa, pct_b, sb, AnalogCrossMode::OppositeSlope, 1.0f, 100.0f);
```

| Argument | Meaning |
| --- | --- |
| `eng_a` | Channel A in engineering units (after affine calibration). |
| `status_a` | Channel A range/fault class (from `RangeMonitor` or `AnalogInput`). |
| `eng_b` | Channel B in engineering units. |
| `status_b` | Channel B range/fault class. |
| `mode` | `AnalogCrossMode::SameSlope` or `AnalogCrossMode::OppositeSlope`. |
| `tol` | Allowed absolute mismatch, abs(a − b) or abs(a + b − S). |
| `span` | Expected a+b for opposite-slope mode (ignored for same-slope). |

Returns: Cross-check result with optional fused value.

## See also

- `io::AnalogInput`, `LuGre`, `LowPass`
