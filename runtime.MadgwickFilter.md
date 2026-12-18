# MadgwickFilter

Runs a Madgwick filter, which estimates an orientation from a gyroscope, an accelerometer, and a magnetometer by gradient descent.

Header <damp/estimation/sensor_fusion.hpp>, Category Attitude and navigation

## Description

Call `step` at every IMU sample, with the time since the previous one:

```cpp
constexpr auto kDesign = design::madgwick({.gyro_error = 0.05});
static constinit MadgwickFilter filt{kDesign.as<float>()};
// each sample:
const Quaternion<float>& q = filt.step(accel, gyro, mag, dt);
```

The orientation is body to world: `q.rotate(v_body)` is in the world frame, with z up and y toward magnetic north. `accel` is the specific force in the body frame, the accelerometer's output: (0, 0, +g) at rest and level. The filter starts at the identity, and turns toward the readings at no more than 2β rad/s.

An accelerometer or a magnetometer reading that is 0 or not finite is left out of the correction, and the other one still corrects. A gyroscope reading or a dt that is not finite, or a negative dt, refuses the whole step, and the estimate is held. `last_status()` is refused in each of these cases.

A failed design does not compile when constant-evaluated, and the error names its status. At run time `valid()` is false and a step changes nothing.

## Designs

| Design | What it does |
| --- | --- |
| `madgwick` | Designs a Madgwick filter, which estimates an orientation from a gyroscope, an accelerometer, and a magnetometer. |

## Construction

- `MadgwickFilter();`: Constructs a filter with no design, which is not `valid()` until it is assigned one.

```cpp
constexpr MadgwickFilter();
```

- `MadgwickFilter(design);`: Constructs the filter from its design, in any scalar, at the identity.

```cpp
template<typename U>
constexpr MadgwickFilter(const design::MadgwickResult<U>& design);
```

## Object functions

- `step(accel, gyro, mag, dt);`: Integrates the gyroscope's rates over `dt`, with a correction toward the accelerometer's and the magnetometer's directions.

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

- `gains();`: Returns the gain β in force.

```cpp
constexpr design::MadgwickGains<T> gains() const;
```

- `set_gains(g);`: Changes the gain β, with the estimate kept.

```cpp
constexpr bool set_gains(const design::MadgwickGains<T>& g);
```

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `g` | The new β, a `MadgwickGains`. |

Returns: True when it is in force. False, with nothing changed, on a filter that is not `valid()` or for a β that `design::madgwick` would refuse.

- `set_gains(result);`: Installs another design, in any scalar, with the estimate kept.

```cpp
template<typename U>
    requires kHeld
constexpr bool set_gains(const design::MadgwickResult<U>& result);
```

On a filter that is not `valid()` it starts the filter, as the constructor does.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `result` | The design. |

Returns: True when it is in force. False, with nothing changed, for a failed design or a β that this scalar cannot hold.

- `valid();`: Returns true when the filter was built from a successful design.

```cpp
constexpr bool valid() const;
```

- `last_status();`: Returns what the last step did with its readings.

```cpp
constexpr UpdateStatus last_status() const;
```

Returns: `ok` when the accelerometer and the magnetometer both corrected the estimate. `refused` when one of them was 0 or not finite and was left out, or when the whole step was refused.

- `reset();`: Returns the estimate to the identity, with the gain kept.

```cpp
constexpr void reset();
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (default: float). |
| `Gains` | Where the gain is stored: `void` (the default) for a member that `set_gains` changes. `Law<kRes, T>` names the type that holds it as a constant. |

## References

- "An efficient orientation filter for inertial and inertial/magnetic sensor arrays" (Madgwick, 2010)
