# MahonyFilter

Runs a Mahony filter, which estimates an orientation and corrects the gyroscope's bias from a gyroscope, an accelerometer, and a magnetometer.

Header <damp/estimation/sensor_fusion.hpp>, Category Attitude and navigation

## Description

Call `step` at every IMU sample, with the time since the previous one:

```cpp
constexpr auto kDesign = design::mahony({.Kp = 1.0, .Ki = 0.1});
static constinit MahonyFilter filt{kDesign.as<float>()};
// each sample:
const Quaternion<float>& q = filt.step(accel, gyro, mag, dt);
```

The orientation is body to world: `q.rotate(v_body)` is in the world frame, with z up and y toward magnetic north. `accel` is the specific force in the body frame, the accelerometer's output: (0, 0, +g) at rest and level. The filter starts at the identity, with no bias.

An accelerometer or a magnetometer reading that is 0 or not finite is left out of the correction, and the other one still corrects. A gyroscope reading or a dt that is not finite, or a negative dt, refuses the whole step, and the estimate and the integral are held. `last_status()` is refused in each of these cases.

A failed design does not compile when constant-evaluated, and the error names its status. At run time `valid()` is false and a step changes nothing.

## Designs

| Design | What it does |
| --- | --- |
| `mahony` | Designs a Mahony filter, which estimates an orientation and corrects the gyroscope's bias from a gyroscope, an accelerometer, and a magnetometer. |

## Construction

- `MahonyFilter();`: Constructs a filter with no design, which is not `valid()` until it is assigned one.

```cpp
constexpr MahonyFilter();
```

- `MahonyFilter(design);`: Constructs the filter from its design, in any scalar, at the identity.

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

Returns: The orientation estimate, body to world, as `orientation()` gives it.

- `orientation();`: Returns the orientation estimate, body to world.

```cpp
constexpr const Quaternion<T>& orientation() const;
```

- `gains();`: Returns the gains Kp and Ki in force.

```cpp
constexpr design::MahonyGains<T> gains() const;
```

- `set_gains(g);`: Changes the gains Kp and Ki, with the estimate and the integral kept.

```cpp
constexpr bool set_gains(const design::MahonyGains<T>& g);
```

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `g` | The new gains, a `MahonyGains`. |

Returns: True when they are in force. False, with nothing changed, on a filter that is not `valid()`, for gains that `design::mahony` would refuse, and, on a `constexpr` design's `::Tunable`, for a Ki other than 0 where its design has 0.

- `set_gains(result);`: Installs another design, in any scalar, with the estimate and the integral kept.

```cpp
template<typename U>
    requires kHeld
constexpr bool set_gains(const design::MahonyResult<U>& result);
```

On a filter that is not `valid()` it starts the filter, as the constructor does.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `result` | The design. |

Returns: True when it is in force. False, with nothing changed, for a failed design, for gains that this scalar cannot hold, and, on a `constexpr` design's `::Tunable`, for a Ki that its design left out.

- `valid();`: Returns true when the filter was built from a successful design.

```cpp
constexpr bool valid() const;
```

- `last_status();`: Returns what the last step did with its readings.

```cpp
constexpr UpdateStatus last_status() const;
```

Returns: `ok` when the accelerometer and the magnetometer both corrected the estimate. `refused` when one of them was 0 or not finite and was left out, or when the whole step was refused.

- `reset();`: Returns the estimate to the identity and clears the integral, with the gains kept.

```cpp
constexpr void reset();
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (default: float). |
| `Gains` | Where the gains are stored: `void` (the default) for members that `set_gains` changes. `Law<kRes, T>` names the type that holds them as constants. |

## References

- "Nonlinear Complementary Filters on the Special Orthogonal Group" (Mahony et al., 2008)
