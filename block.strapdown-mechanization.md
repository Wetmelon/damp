# Strapdown mechanization

Integrates IMU samples into an attitude, a velocity, and a position (strapdown mechanization), in NED or ENU.

Header <damp/estimation/ins_mechanization.hpp>, Category Attitude and navigation

## ImuSample

Holds one IMU sample in the body frame.

| Field | Type | Meaning |
| --- | --- | --- |
| `gyro` | `Vec3<T>` | Angular rate in the body frame [rad/s]. |
| `accel` | `Vec3<T>` | Specific force in the body frame [m/s²], the accelerometer's output: it reads the reaction to gravity at rest. |

## InsState

Holds a strapdown navigation state: orientation, velocity, position, and the IMU's biases.

`q` maps body → nav (`q.rotate`(`v_body`) is in nav). Position/velocity are in the same `NavFrame` as the mechanization call.

| Field | Type | Meaning |
| --- | --- | --- |
| `q` | `Quaternion<T>` | Orientation, body to navigation frame. |
| `v` | `Vec3<T>` | Velocity in the navigation frame [m/s]. |
| `p` | `Vec3<T>` | Position in the navigation frame [m]. |
| `b_g` | `Vec3<T>` | Gyroscope bias in the body frame [rad/s]. |
| `b_a` | `Vec3<T>` | Accelerometer bias in the body frame [m/s²]. |

## NavFrame

Selects the local level navigation frame: NED or ENU.

| Value | Meaning |
| --- | --- |
| `NED` | North, east, down: gravity is (0, 0, +g). |
| `ENU` | East, north, up: gravity is (0, 0, −g). |

## Functions

- `gravity_nav(frame, g);`: Returns the gravity vector in the local level frame [m/s²].

```cpp
template<typename T = double>
constexpr Vec3<T> gravity_nav(NavFrame frame, T g = kStandardGravity<T>);
```

| Argument | Meaning |
| --- | --- |
| `frame` | NED or ENU. |
| `g` | gravity magnitude (default `kStandardGravity`). |

- `ned_from_enu(enu);`: Converts an ENU vector to NED.

```cpp
template<typename T = double>
constexpr Vec3<T> ned_from_enu(const Vec3<T>& enu);
```

ENU $(E,N,U)$ → NED $(N,E,D) = (N,E,-U)$.

- `enu_from_ned(ned);`: Converts a NED vector to ENU.

```cpp
template<typename T = double>
constexpr Vec3<T> enu_from_ned(const Vec3<T>& ned);
```

NED $(N,E,D)$ → ENU $(E,N,U) = (E,N,-D)$.

- `mechanize_step_from_corrected(x, omega, a_b, dt, frame, g);`: Integrates one bias-corrected IMU sample into the navigation state (strapdown mechanization).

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

Open-loop only: updates `q`, `v`, `p` from gyro/accel. No GPS or other aid.

$$
\omega = \omega_m - b_g,\quad
   a_b = a_m - b_a,\quad
   a_n = R(q)\,a_b + g_n,\quad
   v^+ = v + a_n\,\Delta t,\quad
   p^+ = p + v\,\Delta t + \tfrac12 a_n (\Delta t)^2,\quad
   q^+ = q \otimes \Delta q(\omega\,\Delta t)
$$

with the first-order, renormalized $\Delta q = (1, \tfrac12\omega\Delta t)$ (`Quaternion::integrate_body_rates`); $a_n$ uses the start-of-step `q`.

Specific force: at rest $a_b = -R^\top g_n$ (`specific_force_at_rest`). With `q` = I: ENU $a_b \approx (0,0,+g)$; NED $a_b \approx (0,0,-g)$.

| Argument | Meaning |
| --- | --- |
| `x` | state at the start of the interval. |
| `omega` | body-frame angular rate [rad/s] (bias-corrected). |
| `a_b` | body-frame specific force [m/s²] (bias-corrected). |
| `dt` | [s] step (a negative dt, or an `omega`, `a_b`, or dt that is not finite, returns `x`). |
| `frame` | local-level frame for g_n and for interpreting `v`, `p`. |
| `g` | gravity magnitude [m/s²]. |

Returns: state at the end of the interval

- `mechanize_step(x, imu, dt, frame, g);`: Integrates one raw IMU sample into the navigation state, less the state's biases.

```cpp
template<typename T = double>
constexpr InsState<T> mechanize_step(const InsState<T>& x,
                                     const ImuSample<T>& imu,
                                     T dt,
                                     NavFrame frame,
                                     T g = kStandardGravity<T>);
```

Equivalent to `mechanize_step_from_corrected` with $\omega = \omega_m - b_g$ and $a_b = a_m - b_a$.

| Argument | Meaning |
| --- | --- |
| `x` | state at the start of the interval (biases taken from it). |
| `imu` | raw body-frame IMU sample. |
| `dt` | [s] step (a negative dt, or a sample or dt that is not finite, returns `x`). |
| `frame` | NED or ENU. |
| `g` | gravity magnitude [m/s²]. |

Returns: state at the end of the interval

- `specific_force_at_rest(q, frame, g);`: Returns the specific force [m/s²] that an IMU at rest reads in a given orientation.

```cpp
template<typename T = double>
constexpr Vec3<T> specific_force_at_rest(const Quaternion<T>& q,
                                         NavFrame frame,
                                         T g = kStandardGravity<T>);
```

At rest $a_n = 0$ ⇒ $a_b = -R(q)^\top g_n$ (body reading counters gravity). Useful for synthetic IMU generation in tests and SIL.
