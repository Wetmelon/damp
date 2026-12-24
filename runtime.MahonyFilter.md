# MahonyFilter

Runs a Mahony filter, which estimates an orientation and corrects the gyroscope's bias from a gyroscope, an accelerometer, and a magnetometer, or the first two alone.

Header <damp/estimation/sensor_fusion.hpp>, Category Attitude and navigation

## Description

Call `step` at every IMU sample, with the time since the previous one:

```cpp
constexpr auto kDesign = design::mahony({.Kp = 1.0, .Ki = 0.1});
static constinit MahonyFilter filt{kDesign.as<float>()};
// at start-up, at rest: start from the readings rather than the identity
const auto q0 = align_orientation(accel, mag);
const bool started = q0 && filt.set_orientation(*q0); // nothing for a reading of 0 or at a magnetic pole
// each sample:
const Quaternion<float>& q = filt.step(accel, gyro, mag, dt); // or step(accel, gyro, dt) without a magnetometer
const Vec3<float>        b = filt.gyro_bias();                // [rad/s]
```

The orientation is body to navigation frame: `q.rotate(v_body)` is in the frame of the design's `ReferenceFrame`, NED by default (x toward magnetic north, z down) or ENU (y toward magnetic north, z up). `accel` is the specific force in the body frame, the accelerometer's output: (0, 0, −g) at rest and level in NED, (0, 0, +g) in ENU. The filter starts at the identity, with no bias. Without a magnetometer, `step(accel, gyro, dt)` corrects the tilt alone: the heading and the bias about the vertical drift.

`gyro_bias()` is the estimate of the gyroscope's bias, which the filter takes off its rates, and `set_gyro_bias(b)` sets it, from a calibration at rest, say. With Ki = 0 the filter does not move it: a runtime holds the bias it is given, and a `constexpr` design's Law holds none.

An accelerometer or a magnetometer reading that is 0 or not finite is left out of the correction, and the other one still corrects. A gyroscope reading or a dt that is not finite, or a negative dt, refuses the whole step, and the estimate and the bias are held. `last_status()` is refused in each of these cases.

A failed design does not compile when constant-evaluated, and the error names its status. At run time `valid()` is false and a step changes nothing.

## Designs

| Design | What it does |
| --- | --- |
| `mahony` | Designs a Mahony filter, which estimates an orientation and corrects the gyroscope's bias from a gyroscope, an accelerometer, and a magnetometer, or from the first two alone. |

## Construction

- `MahonyFilter();`: Constructs a filter with no design, which is not `valid()` until it is assigned one.

```cpp
constexpr MahonyFilter();
```

- `MahonyFilter(design);`: Constructs the filter from its design, in any scalar, at the identity with no bias.

```cpp
template<typename U>
constexpr MahonyFilter(const design::MahonyResult<U>& design);
```

## Object functions

- `step(accel, gyro, mag, dt);`: Integrates the gyroscope's rates over `dt`, corrected toward the accelerometer's and the magnetometer's directions.

```cpp
constexpr const Quaternion<T>& step(const Vec3<T>& accel,
                                    const Vec3<T>& gyro,
                                    const Vec3<T>& mag,
                                    T dt);
```

| Argument | Meaning |
| --- | --- |
| `accel` | Specific force in the body frame, in any unit: only its direction is used. |
| `gyro` | Angular rate in the body frame [rad/s]. |
| `mag` | Magnetic field in the body frame, in any unit: only its direction is used. |
| `dt` | Time since the previous sample [s]. |

Returns: The orientation estimate, body to navigation frame, as `orientation()` gives it.

- `step(accel, gyro, dt);`: Integrates the gyroscope's rates over `dt`, corrected toward the accelerometer's direction, for an IMU without a magnetometer.

```cpp
constexpr const Quaternion<T>& step(const Vec3<T>& accel, const Vec3<T>& gyro, T dt);
```

The accelerometer corrects roll and pitch, and the bias about the two horizontal axes. The heading and the bias about the vertical are the gyroscope's alone.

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

- `gyro_bias();`: Returns the estimate of the gyroscope's bias, in the body frame [rad/s]: 0 on a `constexpr` design's Law with Ki = 0, which holds none.

```cpp
constexpr Vec3<T> gyro_bias() const;
```

- `set_orientation(q_new);`: Overwrites the orientation estimate with `q`, body to navigation frame, normalized. The bias stays.

```cpp
constexpr bool set_orientation(const Quaternion<T>& q_new);
```

Returns: True when it is in force. False, with nothing changed, for a q with an entry that is not finite or of norm 0.

- `set_gyro_bias(b);`: Overwrites the estimate of the gyroscope's bias [rad/s], which the filter takes off its rates.

```cpp
constexpr bool set_gyro_bias(const Vec3<T>& b);
```

With Ki = 0 the filter holds it as given. A `constexpr` design's Law with Ki = 0 holds no bias, and does not have this function.

Returns: True when it is in force. False, with nothing changed, for an entry that is not finite.

- `gains();`: Returns the gains Kp and Ki in force.

```cpp
constexpr design::MahonyGains<T> gains() const;
```

- `set_gains(g);`: Changes the gains Kp and Ki, with the estimate and the bias kept.

```cpp
constexpr bool set_gains(const design::MahonyGains<T>& g);
```

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `g` | The new gains, a `MahonyGains`. |

Returns: True when they are in force. False, with nothing changed, on a filter that is not `valid()`, for gains that `design::mahony` would refuse, and, on a `constexpr` design's `::Tunable`, for a Ki other than 0 where its design has 0.

- `set_gains(result);`: Installs another design, in any scalar, with the estimate and the bias kept.

```cpp
template<typename U>
constexpr bool set_gains(const design::MahonyResult<U>& result);
```

On a filter that is not `valid()` it starts the filter, as the constructor does.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `result` | The design. |

Returns: True when it is in force. False, with nothing changed, for a failed design, for gains that this scalar cannot hold, on a `constexpr` design's `::Tunable` for a Ki that its design left out, and on a running filter for a design in another frame.

- `valid();`: Returns true when the filter was built from a successful design.

```cpp
constexpr bool valid() const;
```

- `last_status();`: Returns what the last step did with its readings.

```cpp
constexpr UpdateStatus last_status() const;
```

Returns: `ok` when every reading the step took corrected the estimate. `refused` when one of them was 0 or not finite and was left out, or when the whole step was refused.

- `reset();`: Restarts the filter at the identity with no bias, with the gains kept.

```cpp
constexpr void reset();
```

- `reset(q0);`: Restarts the filter at an orientation with no bias, with the gains kept.

```cpp
constexpr bool reset(const Quaternion<T>& q0);
```

| Argument | Meaning |
| --- | --- |
| `q0` | Orientation, body to navigation frame, normalized here. |

Returns: True when the filter restarted. False, with nothing changed, for a q0 with an entry that is not finite or of norm 0.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (default: float). |
| `Gains` | Where the gains are stored: `void` (the default) for members that `set_gains` changes. `Law<kRes, T>` names the type that holds them as constants. |

## References

- "Nonlinear Complementary Filters on the Special Orthogonal Group" (Mahony et al., 2008)
