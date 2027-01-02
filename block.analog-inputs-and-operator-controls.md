# Analog inputs and operator controls

Reads analog inputs, operator sticks, and push-buttons, and mixes stick commands into drive outputs, in `damp::io`.

Header <damp/toolbox/io.hpp>, Category Embedded toolbox

## Overview

These are the input channels a machine wires up, each built from the single blocks of the toolbox (a range monitor, a calibration, a debounce, an edge):

- a sensor on an ADC, in volts, mA, or counts: `io::AnalogInput`, which checks the raw reading for a broken wire, then scales it to units; two redundant sensors that must agree: `io::RedundantAnalogPair`;

- a joystick or an RC stick: `io::AxisInput`, its calibration, center dead zone, and expo;

- a momentary push-button: `io::Button`, debounced, with its press and release edges and a long press. A maintained switch is a plain `Debounce`, with a `RisingEdge` or a `FallingEdge` where the change matters;

- stick commands into the wheels or tracks of a vehicle (drive mixing): `io::differential_drive` (tank), `io::iso_c_drive`, `io::h_pattern`, and `io::steer_map` for two tracks, and `io::holonomic_drive` for four mecanum or omni wheels.

Each channel ticks with its raw reading, `step(raw)`, and the button with the time since its last call, `step(raw, dt)`. Each is `constexpr` and allocation-free.

#### Example

```cpp
// A mecanum base on a stick's three axes, in 12-bit ADC counts, that moves only while
// a button is held down for more than 1 s, debounced for 20 ms
constexpr float      kTs = 0.01f;                                    // [s]
constexpr auto       kStick = two_point_cal(0.0f, -1.0f, 4095.0f, 1.0f); // counts → [-1, 1]
io::AxisInput<float> stick_x{kStick, 0.05f};
io::AxisInput<float> stick_y{kStick, 0.05f};
io::AxisInput<float> stick_r{kStick, 0.05f, 0.5f}; // rotation: softer near center
io::Button<float>    enable{0.02f, 1.0f};

io::HolonomicOutput<float> wheels(float x, float y, float r, bool enable_pin) { // each tick
    enable.step(enable_pin, kTs);
    const auto out = io::holonomic_drive(stick_x.step(x), stick_y.step(y), stick_r.step(r));
    return enable.held() ? out : io::HolonomicOutput<float>{};
}
```

## io::AnalogInput

Reads one analog sensor: checks the raw reading against its range and fault bands, then calibrates it to engineering units.

The raw value is classified first, because a wire fault is a property of the raw volts or mA, not of the scaled value, and then scaled. `step(raw)` returns the engineering value, and `status()` and `faulted()` report the channel health from the same tick.

```cpp
io::AnalogInput<float> level{
    two_point_cal(0.5f, 0.0f, 4.5f, 100.0f),   // 0.5–4.5 V → 0–100 %
    // NE43 fault bands
    RangeMonitor<float>{{.valid = {.lower = 0.5f, .upper = 4.5f}, .fault = {.lower = 0.25f, .upper = 4.75f}}}};
float pct = level.step(volts);
if (level.faulted()) flag_wire_break();
```

- `AnalogInput();`: Constructs an input with the identity calibration and an unbounded range.

```cpp
constexpr AnalogInput();
```

- `AnalogInput(cal, monitor);`: Constructs an input from its calibration and its range monitor.

```cpp
constexpr AnalogInput(const AffineCal<T>& cal, const RangeMonitor<T>& monitor);
```

- `step(raw);`: Validates the raw reading, scales it, stores both results, and returns the engineering value, `value()`.

```cpp
constexpr T step(T raw);
```

- `value();`: Returns the engineering value of the last tick.

```cpp
constexpr T value() const;
```

- `status();`: Returns the range status of the last raw reading.

```cpp
constexpr SignalStatus status() const;
```

- `valid();`: Returns true if the last raw reading was within the valid span.

```cpp
constexpr bool valid() const;
```

- `faulted();`: Returns true if the last raw reading was a wire fault.

```cpp
constexpr bool faulted() const;
```

## io::RedundantAnalogPair

Reads two redundant analog sensors and cross-checks them, with the same slope or an opposite slope.

Each channel is an `AnalogInput` (range and fault check on the raw reading, then calibration to engineering units). Each tick steps both channels, and `cross_check_analog` compares them according to `AnalogCrossMode`. Use it for redundant pressure, position, or joystick sensors.

```cpp
io::RedundantAnalogPair<float> rail{
    {two_point_cal(0.5f, 0.f, 4.5f, 250.f),
     RangeMonitor<float>{{.valid = {.lower = 0.5f, .upper = 4.5f}, .fault = {.lower = 0.25f, .upper = 4.75f}}}},
    {two_point_cal(0.5f, 0.f, 4.5f, 250.f),
     RangeMonitor<float>{{.valid = {.lower = 0.5f, .upper = 4.5f}, .fault = {.lower = 0.25f, .upper = 4.75f}}}},
    AnalogCrossMode::SameSlope,
    5.f}; // 5 bar agreement
auto r = rail.step(v_a, v_b);
if (r.agree()) set_pressure(r.value);
```

- `RedundantAnalogPair();`: Constructs a pair of default inputs with the same-slope mode and a tolerance of 0.

```cpp
constexpr RedundantAnalogPair();
```

- `RedundantAnalogPair(channel_a, channel_b, mode, tol, span);`: Constructs a pair from its two channels and the cross-check.

```cpp
constexpr RedundantAnalogPair(AnalogInput<T> channel_a,
                              AnalogInput<T> channel_b,
                              AnalogCrossMode mode,
                              T tol,
                              T span = T{0});
```

| Argument | Meaning |
| --- | --- |
| `channel_a` | Channel A. |
| `channel_b` | Channel B. |
| `mode` | Same slope or opposite slope. |
| `tol` | Allowed absolute mismatch, in engineering units. |
| `span` | Expected a + b for the opposite-slope mode (ignored for the same slope). |

- `step(raw_a, raw_b);`: Steps both channels with their raw readings and returns the cross-check result, `last()`.

```cpp
constexpr AnalogCrossResult<T> step(T raw_a, T raw_b);
```

- `last();`: Returns the cross-check result of the last tick.

```cpp
constexpr const AnalogCrossResult<T>& last() const;
```

- `channel_a();`: Returns channel A.

```cpp
constexpr const AnalogInput<T>& channel_a() const;
```

- `channel_b();`: Returns channel B.

```cpp
constexpr const AnalogInput<T>& channel_b() const;
```

## io::AxisInput

Shapes a joystick or RC stick reading into a command.

Where `AnalogInput` validates a sensor, this shapes an operator input. Each `step(raw)` runs four stages. The calibration `cal.apply(raw)` takes the raw counts or volts to about `[-1, 1]`, and the result is clamped to that range before shaping. `scaled_deadband(·, dz)` ignores slop around center and keeps the full range. `expo(·, k)` softens the response near center for fine control. The result is multiplied by the scale, with its sign reversed if inverted, to the actuator command range.

```cpp
io::AxisInput<float> steer{
    two_point_cal(0.0f, -1.0f, 4095.0f, 1.0f), // 12-bit ADC → [-1, 1]
    0.05f,   // 5% center dead zone
    0.6f,    // expo
    1.0f};   // output scale
float cmd = steer.step(adc);
```

- `AxisInput();`: Constructs an axis with the identity calibration, no dead zone, a linear response, and a scale of 1.

```cpp
constexpr AxisInput();
```

- `AxisInput(cal, deadzone, expo_k, scale, invert);`: Constructs an axis from its calibration and shaping.

```cpp
constexpr AxisInput(const AffineCal<T>& cal,
                    T deadzone = T{0},
                    T expo_k = T{0},
                    T scale = T{1},
                    bool invert = false);
```

| Argument | Meaning |
| --- | --- |
| `cal` | Calibration from the raw reading to about `[-1, 1]`. |
| `deadzone` | Center dead zone as a fraction, 0 up to but not including 1 (see `scaled_deadband`). |
| `expo_k` | Expo factor in `[0, 1]` (see `expo`). |
| `scale` | Output scale. |
| `invert` | True to reverse the sign of the output. |

- `step(raw);`: Runs the raw reading through the chain and returns the command, `value()`.

```cpp
constexpr T step(T raw);
```

- `value();`: Returns the command of the last tick.

```cpp
constexpr T value() const;
```

- `set_deadzone(deadzone);`: Sets the center dead zone, a fraction from 0 up to but not including 1.

```cpp
constexpr void set_deadzone(T deadzone);
```

- `set_expo(expo_k);`: Sets the expo factor, in `[0, 1]`.

```cpp
constexpr void set_expo(T expo_k);
```

- `set_scale(scale);`: Sets the output scale.

```cpp
constexpr void set_scale(T scale);
```

- `set_invert(invert);`: Sets whether the output sign is reversed.

```cpp
constexpr void set_invert(bool invert);
```

- `deadzone();`: Returns the center dead zone.

```cpp
constexpr T deadzone() const;
```

- `expo_k();`: Returns the expo factor.

```cpp
constexpr T expo_k() const;
```

- `scale();`: Returns the output scale.

```cpp
constexpr T scale() const;
```

- `invert();`: Returns true if the output sign is reversed.

```cpp
constexpr bool invert() const;
```

## io::Button

Debounces a momentary push-button and reports its press and release edges and a long press.

`down()` is the debounced level; `pressed()`/`released()` are one-tick edges; `held()` is true once the button has been down continuously past the hold time. A zero hold time (default) makes `held()` track `down()`.

- `Button();`: Constructs a button with no debounce time and no hold time.

```cpp
constexpr Button();
```

- `Button(debounce_time, hold_time);`: Constructs a button with the given debounce time and hold time, in the units of the step's dt.

```cpp
constexpr Button(T debounce_time, T hold_time = T{0});
```

- `step(raw, dt);`: Updates the button with the raw electrical state and the elapsed time `dt`.

```cpp
constexpr void step(bool raw, T dt);
```

- `down();`: Returns the debounced level.

```cpp
constexpr bool down() const;
```

- `pressed();`: Returns true for one tick on a press.

```cpp
constexpr bool pressed() const;
```

- `released();`: Returns true for one tick on a release.

```cpp
constexpr bool released() const;
```

- `held();`: Returns true while the button has been down past the hold time.

```cpp
constexpr bool held() const;
```

- `reset();`: Clears the debounce, the hold timer, and every output.

```cpp
constexpr void reset();
```

## io::DrivePair

Holds the left and right commands of a two-track drive.

| Field | Type | Meaning |
| --- | --- | --- |
| `left` | `T` | Left track command. |
| `right` | `T` | Right track command. |

## io::HolonomicOutput

Holds the four wheel commands of a mecanum or omni drive in the X configuration.

| Field | Type | Meaning |
| --- | --- | --- |
| `front_left` | `T` | Front-left wheel command. |
| `front_right` | `T` | Front-right wheel command. |
| `rear_left` | `T` | Rear-left wheel command. |
| `rear_right` | `T` | Rear-right wheel command. |

## Functions

- `io::differential_drive(throttle, turn);`: Mixes a throttle and a turn command into left and right track commands, as a differential (tank) drive does.

```cpp
template<typename T>
constexpr DrivePair<T> differential_drive(T throttle, T turn);
```

The mixing is

$$
\text{left} = v + \omega,\qquad \text{right} = v - \omega
$$

with anti-clip normalization: if either wheel command would exceed $[-1, 1]$, both are scaled down by the overshoot so the turn/throttle ratio is preserved instead of clamping one wheel, which would distort the commanded curvature. Inputs are expected in $[-1, 1]$ (for example from `AxisInput`). It is also the ISO-S (speed-summed) travel stick and the single-stick arcade mixer (steer axis → `turn`, throttle axis → `throttle`): the turn is a fixed track difference, so a turn at zero throttle spins in place. `iso_c_drive` makes the turn scale with the throttle instead.

```cpp
auto [l, r] = io::differential_drive(0.8f, 0.5f); // preserves 0.8:0.5 split
```

| Argument | Meaning |
| --- | --- |
| `throttle` | forward/back command in [-1, 1]. |
| `turn` | turn-rate command in [-1, 1] (positive → turn one way). |

- `io::h_pattern(left_lever, right_lever);`: Passes each lever of a two-lever (H-pattern) drive to its own track, with no mixing.

```cpp
template<typename T>
constexpr DrivePair<T> h_pattern(T left_lever, T right_lever);
```

Each stick drives its own track directly: both forward goes straight, a split spins in place, as on a dozer or skid-steer. Each lever is clamped to $[-1, 1]$.

| Argument | Meaning |
| --- | --- |
| `left_lever` | left-track command in [-1, 1]. |
| `right_lever` | right-track command in [-1, 1]. |

- `io::iso_c_drive(throttle, turn);`: Mixes a throttle and a curvature command into left and right track commands, as the ISO-C single-stick travel control does.

```cpp
template<typename T>
constexpr DrivePair<T> iso_c_drive(T throttle, T turn);
```

The steer axis commands a curvature, not a fixed track difference, so the turn scales with the throttle:

$$
\text{left} = v\,(1+\omega),\qquad \text{right} = v\,(1-\omega),
$$

so $\omega$ sets the turn radius (full steer pivots about the inner track) and there is no spin in place at zero throttle. The anti-clip normalization is that of `differential_drive`. Use it for travel and road driving, where the zero-speed spin of ISO-S is undesirable.

| Argument | Meaning |
| --- | --- |
| `throttle` | forward/back command in [-1, 1]. |
| `turn` | curvature command in [-1, 1]. |

- `io::steer_map(inner_curve, throttle, turn);`: Mixes a throttle and a turn command into track commands through a steering curve you supply.

```cpp
template<typename Surface, typename T>
constexpr DrivePair<T> steer_map(const Surface& inner_curve, T throttle, T turn);
```

Where `differential_drive` and `iso_c_drive` fix the surface in closed form, this reads the inner-track command from a 2-D curve over $(|throttle|, |turn|)$: the outer track runs at the commanded throttle, the inner track takes the curve value, the sign of `turn` picks which side is inner, and the sign of `throttle` sets travel direction (car-like in reverse, as in `iso_c_drive`). It expresses geometries neither closed form can, for example pivoting about the inner track at low speed and holding a fixed inner-track ratio at high speed (a 3×3 `LUT2D` calibration).

`inner_curve` is any callable $(|throttle|, |turn|) \to$ inner-track command, so the interpolation is your choice: a bilinear `LUT2D`, a spline, or a closed-form lambda. Outputs are clamped to $[-1, 1]$ to guard a mis-authored table.

```cpp
// Pivot at half throttle, inner track holds 0.5 at full throttle.
LUT2D<3, 3, float> inner{{0,0.5f,1}, {0,0.5f,1},
    {{0,0,0}, {0.5f,0.25f,0}, {1,0.75f,0.5f}}};
auto [l, r] = io::steer_map(inner, throttle, turn);
```

| Argument | Meaning |
| --- | --- |
| `inner_curve` | inner-track response surface, indexed by the magnitudes of throttle and turn. |
| `throttle` | forward/back command in [-1, 1]. |
| `turn` | steer command in [-1, 1]. |

- `io::holonomic_drive(x, y, rotation);`: Mixes a body-frame velocity command into the four wheel commands of a mecanum or omni drive.

```cpp
template<typename T>
constexpr HolonomicOutput<T> holonomic_drive(T x, T y, T rotation);
```

The mixing is:

$$
\begin{aligned}
   \text{FL} &= y + x + \omega, & \text{FR} &= y - x - \omega, \\
   \text{RL} &= y - x + \omega, & \text{RR} &= y + x - \omega,
   \end{aligned}
$$

where $y$ is forward, $x$ is strafe-right, and $\omega$ is yaw. The $\pm x$ handedness follows the diagonal (X) roller pattern (`FL, RR` one lay; `FR, RL` the other), the only pattern that strafes; a left/right split would spin instead. Mecanum-H and omni-X reduce to this same law.

Anti-clip normalization scales all four wheels by the common overshoot so the translation/rotation blend is preserved when a combined command saturates. Pure forward, strafe, or yaw inputs give the canonical holonomic wheel patterns.

| Argument | Meaning |
| --- | --- |
| `x` | strafe-right command in [-1, 1]. |
| `y` | forward command in [-1, 1]. |
| `rotation` | yaw command in [-1, 1]. |

## See also

- `RangeMonitor`, `AffineCal`, `Debounce`
