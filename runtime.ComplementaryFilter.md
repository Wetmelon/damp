# ComplementaryFilter

Fuses a rate that drifts with an absolute reading that is noisy, to estimate an orientation or one scalar.

Header <damp/estimation/sensor_fusion.hpp>, Category Attitude and navigation

## Description

Each step propagates the estimate with the rate over dt, then blends it toward the reading:

$$
x \leftarrow \alpha\,(x \oplus \dot x\,dt) + (1 - \alpha)\,x_{\text{reading}}, \qquad
   \alpha = \frac{\tau}{\tau + dt} .
$$

The rate is high-passed and the reading low-passed at the same crossover $1/\tau$, at any sample rate. A larger τ trusts the rate longer. `design::complementary` sets τ, and its options pick what the filter estimates:

- `ComplementaryFilter<T>`, the default, estimates an orientation from a gyroscope and an accelerometer. Its tick is `step(accel, gyro, dt)`, and `orientation()` is the estimate.

- `ComplementaryFilter<T, T>`, from a design with a `ScalarEstimate`, estimates one scalar from a reading and its rate: a tilt angle from an inclinometer and one gyroscope axis, or an altitude from a barometer and a vertical speed. Its tick is `step(measurement, rate, dt)`, and `value()` is the estimate.

```cpp
// an orientation
constexpr auto kAttitude = design::complementary({.tau = 0.5});
static constinit ComplementaryFilter attitude{kAttitude.as<float>()}; // ComplementaryFilter<float>
// each sample:
const Quaternion<float>& q = attitude.step(accel, gyro, dt);

// one scalar
constexpr auto kTilt = design::complementary({.tau = 0.5}, design::ScalarEstimate{});
static constinit ComplementaryFilter tilt{kTilt.as<float>()}; // ComplementaryFilter<float, float>
// each sample:
const float angle = tilt.step(inclinometer, gyro_rate, dt);
```

The orientation is body to navigation frame: `q.rotate(v_body)` is in the frame of the design's `ReferenceFrame`, NED by default. `accel` is the specific force in the body frame, which is the accelerometer's output: (0, 0, −g) at rest and level in NED, (0, 0, +g) in ENU. The accelerometer does not observe yaw, so the gyroscope alone carries it.

The first usable reading sets the estimate outright, so it does not ramp from 0 or from the identity. `reset()` waits for the next one, and `set_orientation(q)` sets the estimate, its yaw included, from which the next reading blends. A reading that cannot be used (not finite, or an accelerometer that reads 0) skips the blend, and the rate alone carries the estimate. A rate or a dt that is not finite, or a negative dt, refuses the whole step, and the estimate is held. `last_status()` is refused in each of these cases.

A failed design does not compile when constant-evaluated, and the error names its status. At run time `valid()` is false and a step changes nothing.

For a gyroscope bias estimate use `MahonyFilter`, and for a covariance, `ESKFOrientationFilter`.

## Designs

| Design | What it does |
| --- | --- |
| `complementary` | Designs a complementary filter, which fuses a rate with a reading of the same quantity. |

## Construction

### `ComplementaryFilter<T, T, Gains>`

- `ComplementaryFilter();`: Constructs a filter with no design, which is not `valid()` until it is assigned one.

```cpp
constexpr ComplementaryFilter();
```

- `ComplementaryFilter(design);`: Constructs the filter from its design, in any scalar, at 0.

```cpp
template<typename U>
constexpr ComplementaryFilter(const design::ComplementaryResult<U, design::ScalarEstimate>& design);
```

### `ComplementaryFilter<T, Quaternion<T>, Gains>`

- `ComplementaryFilter();`: Constructs a filter with no design, which is not `valid()` until it is assigned one.

```cpp
constexpr ComplementaryFilter();
```

- `ComplementaryFilter(design);`: Constructs the filter from its design, in any scalar, at the identity.

```cpp
template<typename U>
constexpr ComplementaryFilter(const design::ComplementaryResult<U, design::OrientationEstimate>& design);
```

## Object functions

### `ComplementaryFilter<T, T, Gains>`

- `step(measurement, rate, dt);`: Integrates the rate over `dt`, then blends the estimate toward the measurement.

```cpp
constexpr T step(T measurement, T rate, T dt);
```

The first finite measurement sets the estimate, which stays at 0 until then. After it, a measurement that is not finite skips the blend. A rate or a `dt` that is not finite, a negative `dt`, or a filter that is not `valid()` refuses the whole step, and changes nothing.

| Argument | Meaning |
| --- | --- |
| `measurement` | Absolute reading. |
| `rate` | Its rate of change [units/s]. |
| `dt` | Time since the previous sample [s]. |

Returns: The estimate, as `value()` gives it.

- `value();`: Returns the estimate, in the measurement's units.

```cpp
constexpr T value() const;
```

- `gains();`: Returns the crossover time constant τ in force.

```cpp
constexpr design::ComplementarySpec<T> gains() const;
```

- `set_gains(g);`: Changes the crossover time constant τ, with the estimate kept.

```cpp
constexpr bool set_gains(const design::ComplementarySpec<T>& g);
```

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `g` | The new τ, a `ComplementarySpec`. |

Returns: True when it is in force. False, with nothing changed, on a filter that is not `valid()` or for a τ that `design::complementary` would refuse.

- `set_gains(result);`: Installs another design, in any scalar, with the estimate kept.

```cpp
template<typename U>
constexpr bool set_gains(const design::ComplementaryResult<U, design::ScalarEstimate>& result);
```

On a filter that is not `valid()` it starts the filter, as the constructor does.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `result` | The design. |

Returns: True when it is in force. False, with nothing changed, for a failed design or a τ that this scalar cannot hold.

- `valid();`: Returns true when the filter was built from a successful design.

```cpp
constexpr bool valid() const;
```

- `last_status();`: Returns what the last step did with its measurement.

```cpp
constexpr UpdateStatus last_status() const;
```

Returns: `ok` when the measurement was blended in. `refused` when it was not finite, so the rate alone moved the estimate, or when the whole step was refused.

- `reset();`: Returns the estimate to 0; the next finite measurement sets it.

```cpp
constexpr void reset();
```

### `ComplementaryFilter<T, Quaternion<T>, Gains>`

- `step(accel, gyro, dt);`: Integrates the gyroscope's rates over `dt`, then blends the estimate toward the accelerometer's tilt.

```cpp
constexpr const Quaternion<T>& step(const Vec3<T>& accel, const Vec3<T>& gyro, T dt);
```

An accelerometer reading that is 0 or not finite skips the blend. A gyroscope reading or a `dt` that is not finite, a negative `dt`, or a filter that is not `valid()` refuses the whole step, and changes nothing.

| Argument | Meaning |
| --- | --- |
| `accel` | Specific force in the body frame, in any unit: only its direction is used. |
| `gyro` | Angular rate in the body frame [rad/s]. |
| `dt` | Time since the previous sample [s]. |

Returns: The orientation estimate, body to navigation frame, as `orientation()` gives it.

- `orientation();`: Returns the orientation estimate, body to navigation frame.

```cpp
constexpr const Quaternion<T>& orientation() const;
```

- `frame();`: Returns the navigation frame of the estimate, the design's `ReferenceFrame`: NED by default.

```cpp
constexpr NavFrame frame() const;
```

- `set_orientation(q_new);`: Overwrites the orientation estimate with `q`, body to navigation frame, normalized.

```cpp
constexpr bool set_orientation(const Quaternion<T>& q_new);
```

The next usable accelerometer reading blends toward its tilt from there, as from any estimate, and the yaw stays the one given until the gyroscope moves it.

Returns: True when it is in force. False, with nothing changed, for a q with an entry that is not finite or of norm 0.

- `gains();`: Returns the crossover time constant τ in force.

```cpp
constexpr design::ComplementarySpec<T> gains() const;
```

- `set_gains(g);`: Changes the crossover time constant τ, with the estimate kept.

```cpp
constexpr bool set_gains(const design::ComplementarySpec<T>& g);
```

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `g` | The new τ, a `ComplementarySpec`. |

Returns: True when it is in force. False, with nothing changed, on a filter that is not `valid()` or for a τ that `design::complementary` would refuse.

- `set_gains(result);`: Installs another design, in any scalar, with the estimate kept.

```cpp
template<typename U>
constexpr bool set_gains(const design::ComplementaryResult<U, design::OrientationEstimate>& result);
```

On a filter that is not `valid()` it starts the filter, as the constructor does.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `result` | The design. |

Returns: True when it is in force. False, with nothing changed, for a failed design, a τ that this scalar cannot hold, or, on a running filter, a design in another frame.

- `valid();`: Returns true when the filter was built from a successful design.

```cpp
constexpr bool valid() const;
```

- `last_status();`: Returns what the last step did with its readings.

```cpp
constexpr UpdateStatus last_status() const;
```

Returns: `ok` when the accelerometer's tilt was blended in. `refused` when the accelerometer's reading was 0 or not finite, so the gyroscope alone moved the estimate, or when the whole step was refused.

- `reset();`: Returns the estimate to the identity; the next usable accelerometer reading sets the tilt.

```cpp
constexpr void reset();
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (default: float). |
| `Estimate` | What the filter estimates: `Quaternion<T>` (the default) or `T`. |
| `Gains` | Where the gains are stored: `void` (the default) for members that `set_gains` changes. `Law<kRes, T>` names the type that holds them as constants. |

## Compare with MATLAB®

Compare with MATLAB®'s complementaryFilter, which also takes a magnetometer. For one, a `MahonyFilter` with Ki = 0 is the same blend on rotations, with τ = 1/Kp.

## References

- "A Comparison of Complementary and Kalman Filtering" (Higgins, 1975), IEEE Trans. Aerospace and Electronic Systems 11(3)
- "Nonlinear Complementary Filters on the Special Orthogonal Group" (Mahony et al., 2008)
