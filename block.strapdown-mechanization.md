# Strapdown mechanization

Integrates IMU samples into an orientation, a velocity, and a position (strapdown mechanization), in NED or ENU.

Header <damp/estimation/ins_mechanization.hpp>, Category Attitude and navigation

## Overview

Mechanization is the open-loop integration that turns a stream of IMU readings into a navigation state, without a filter or an aiding reading. "Strapdown" means the sensors are fixed to the vehicle, and the rotation is done in software. Without aiding it is dead reckoning: the IMU's biases and noise make the position drift without bound. `InsNavigator` (`damp/estimation/ins_eskf.hpp`) runs the same integration and corrects it with GNSS positions, velocities, headings, or poses. Use these functions to dead-reckon between fixes, or to simulate the readings of an IMU in a test or a SIL.

#### Example

```cpp
InsState<double> x{};                 // at the origin, at rest, and level, in NED
const ImuSample<double> imu{
    .gyro = Vec3<double>{0.0, 0.0, 0.0},
    .accel = specific_force_at_rest(x.q, NavFrame::NED), // (0, 0, −g): the reading points up
};
x = mechanize_step(x, imu, 0.01, NavFrame::NED); // still at rest, 10 ms later
```

#### Each step

- It integrates the gyroscope's rates into the orientation.

- It turns the accelerometer's reading, the specific force, into the navigation frame.

- It adds gravity, which gives the acceleration.

- It integrates the acceleration once into the velocity, and twice into the position.

#### Frames

The navigation frame is a local level frame, NED or ENU (`NavFrame`, and the table in `damp/estimation/navigation.hpp`), on a flat Earth: the Earth's rate, the transport rate, and the ellipsoid are not modeled. The orientation `q` is body to navigation frame: `q.rotate(v_body)` is in the navigation frame. The samples are in the body frame, in rad/s and m/s². The accelerometer reads the reaction to gravity, so at rest $a_b = -R(q)^\top g_n$, which `specific_force_at_rest` gives: (0, 0, −g) level in NED, and (0, 0, +g) level in ENU.

## ImuSample

Holds one IMU sample in the body frame.

| Field | Type | Meaning |
| --- | --- | --- |
| `gyro` | `Vec3<T>` | Angular rate in the body frame [rad/s]. |
| `accel` | `Vec3<T>` | Specific force in the body frame [m/s²], the accelerometer's output: it reads the reaction to gravity at rest. |

## InsState

Holds a strapdown navigation state: orientation, velocity, position, and the IMU's biases.

`q` is the orientation body to navigation frame: `q.rotate(v_body)` is in the navigation frame. `v` and `p` are in the navigation frame of the mechanization or the navigator that moves them.

| Field | Type | Meaning |
| --- | --- | --- |
| `q` | `Quaternion<T>` | Orientation, body to navigation frame. |
| `v` | `Vec3<T>` | Velocity in the navigation frame [m/s]. |
| `p` | `Vec3<T>` | Position in the navigation frame [m]. |
| `b_g` | `Vec3<T>` | Gyroscope bias in the body frame [rad/s]. |
| `b_a` | `Vec3<T>` | Accelerometer bias in the body frame [m/s²]. |

## Functions

- `mechanize_step_from_corrected(x, omega, a_b, dt, frame, g);`: Integrates one IMU sample, its biases already taken off, into a navigation state.

```cpp
template<typename T = double>
constexpr InsState<T> mechanize_step_from_corrected(
    const InsState<T>& x,
    const Vec3<T>& omega,
    const Vec3<T>& a_b,
    T dt,
    NavFrame frame,
    T g = kStandardGravity<T>);
```

It moves `q`, `v`, and `p` open loop, with no aiding reading, and keeps the biases. The step is

$$
\omega = \omega_m - b_g,\quad
   a_b = a_m - b_a,\quad
   a_n = R(q)\,a_b + g_n,\quad
   v^+ = v + a_n\,\Delta t,\quad
   p^+ = p + v\,\Delta t + \tfrac12 a_n (\Delta t)^2,\quad
   q^+ = q \otimes \Delta q(\omega\,\Delta t)
$$

with the first-order, renormalized $\Delta q = (1, \tfrac12\omega\Delta t)$ (`Quaternion::integrate_body_rates`), and $a_n$ from the orientation at the start of the step.

| Argument | Meaning |
| --- | --- |
| `x` | The state at the start of the step. |
| `omega` | Angular rate in the body frame, less the gyroscope's bias [rad/s]. |
| `a_b` | Specific force in the body frame, less the accelerometer's bias [m/s²]. |
| `dt` | Length of the step [s]. A negative `dt`, or an `omega`, `a_b`, or `dt` that is not finite, returns `x`. |
| `frame` | Navigation frame, NED or ENU: the direction of gravity, and the frame of `v` and `p`. |
| `g` | Magnitude of gravity [m/s²] (default: `kStandardGravity`). |

Returns: The state at the end of the step.

- `mechanize_step(x, imu, dt, frame, g);`: Integrates one IMU sample, as read, into a navigation state, less the state's biases.

```cpp
template<typename T = double>
constexpr InsState<T> mechanize_step(const InsState<T>& x,
                                     const ImuSample<T>& imu,
                                     T dt,
                                     NavFrame frame,
                                     T g = kStandardGravity<T>);
```

It is `mechanize_step_from_corrected` with $\omega = \omega_m - b_g$ and $a_b = a_m - b_a$.

| Argument | Meaning |
| --- | --- |
| `x` | The state at the start of the step, whose biases are taken off the sample. |
| `imu` | The sample in the body frame, as read: the angular rate [rad/s] and the specific force [m/s²]. |
| `dt` | Length of the step [s]. A negative `dt`, or a sample or a `dt` that is not finite, returns `x`. |
| `frame` | Navigation frame, NED or ENU. |
| `g` | Magnitude of gravity [m/s²] (default: `kStandardGravity`). |

Returns: The state at the end of the step.

- `specific_force_at_rest(q, frame, g);`: Returns the specific force that an accelerometer at rest reads in an orientation.

```cpp
template<typename T = double>
constexpr Vec3<T> specific_force_at_rest(const Quaternion<T>& q,
                                         NavFrame frame,
                                         T g = kStandardGravity<T>);
```

At rest $a_n = 0$, so $a_b = -R(q)^\top g_n$: the reading opposes gravity. Use it to simulate an IMU's readings in a test or a SIL.

| Argument | Meaning |
| --- | --- |
| `q` | Orientation, body to navigation frame. |
| `frame` | Navigation frame, NED or ENU. |
| `g` | Magnitude of gravity [m/s²] (default: `kStandardGravity`). |

Returns: The specific force in the body frame [m/s²].

## References

- "Quaternion kinematics for the error-state Kalman filter" (Solà, 2017), §5.4
- "Principles of GNSS, Inertial, and Multisensor Integrated Navigation Systems" (Groves, 2013)
