# ESKFOrientationFilter

Runs an error-state Kalman filter that estimates an orientation and the gyroscope's bias from an IMU, with or without a magnetometer.

Header <damp/estimation/sensor_fusion.hpp>, Category Attitude and navigation

## Description

Call `step` at every IMU sample, with the time since the previous one. The design picks its form: `step(accel, gyro, dt)` on one from `design::eskf_imu` (NY = 3), or `step(accel, gyro, mag, dt, g_nav, m_nav)` on one from `design::eskf_marg` (NY = 6).

```cpp
constexpr auto kDesign = design::eskf_marg({.gyro_density = 0.003, .gyro_bias_walk = 1e-4,
                                            .accel_std = 0.3, .mag_std = 3.0});
static constinit ESKFOrientationFilter filt{kDesign.as<float>()}; // NY = 6, deduced from the design

const Vec3<float> gravity = gravity_nav(NavFrame::NED, kStandardGravity<float>);
const Vec3<float> field{20.0F, 0.0F, 45.0F}; // the local magnetic field in NED [µT]
// each sample:
const Quaternion<float>& q = filt.step(accel, gyro, mag, dt, gravity, field);
```

The orientation is body to navigation frame: `q.rotate(v_body)` is in the frame of `g_nav` and `m_nav`, NED by default. `accel` is the specific force in the body frame, the accelerometer's output in m/s²: (0, 0, −g) at rest and level in NED, (0, 0, +g) in ENU. The estimated bias, `gyro_bias()`, is taken off the gyroscope's rates. `covariance()` is the covariance of the orientation's error (a rotation in the body frame, in rad), then of the bias's.

The accelerometer reads gravity plus the body's acceleration, which tilts the estimate under motion. `set_accel_gate` skips the readings whose magnitude is far from gravity. The gate does not apply to the magnetometer, so the heading is still corrected under motion.

A gyroscope reading or a dt that is not finite, or a negative dt, refuses the whole step: the estimate and its covariance are held. An accelerometer or magnetometer reading that is not finite is left out. `last_status()` is refused in each of these cases.

A failed design does not compile when constant-evaluated, and the error names its status. At run time `valid()` is false and a step changes nothing.

## Designs

| Design | What it does |
| --- | --- |
| `eskf_imu` | Designs an attitude filter for an IMU without a magnetometer, which estimates an orientation and the gyroscope's bias with their covariance. |
| `eskf_marg` | Designs an attitude filter for an IMU with a magnetometer, which estimates an orientation and the gyroscope's bias with their covariance. |
| `ins_eskf` | Designs the filter of a strapdown inertial navigator, which estimates position, velocity, orientation, and the IMU's biases. |

## Construction

- `ESKFOrientationFilter();`: Constructs a filter with no design, which is not `valid()` until it is assigned one.

```cpp
constexpr ESKFOrientationFilter();
```

- `ESKFOrientationFilter(design);`: Constructs the filter from its design, in any scalar, at the identity with no bias.

```cpp
template<typename U>
constexpr ESKFOrientationFilter(const design::ESKFResult<NDX, NY, U>& design);
```

A failed design does not compile when constant-evaluated, and the error names its status. At run time `valid()` is false and a step changes nothing.

| Argument | Meaning |
| --- | --- |
| `design` | The design, from `design::eskf_imu` or `design::eskf_marg`. |

- `ESKFOrientationFilter(other);`: Constructs the same filter in another scalar, with its state, gate, and last status.

```cpp
template<typename U>
constexpr ESKFOrientationFilter(const ESKFOrientationFilter<U, NY>& other);
```

## Object functions

- `step(accel, gyro, dt, g_nav);`: Runs one step without a magnetometer (NY = 3): integrates the gyroscope, then corrects the tilt with the accelerometer.

```cpp
constexpr const Quaternion<T>& step(const Vec3<T>& accel,
                                    const Vec3<T>& gyro,
                                    T dt,
                                    const Vec3<T>& g_nav = gravity_nav(NavFrame::NED, kStandardGravity<T>));
```

The accelerometer does not observe yaw, which drifts with the gyroscope.

| Argument | Meaning |
| --- | --- |
| `accel` | Specific force in the body frame [m/s²]. |
| `gyro` | Angular rate in the body frame [rad/s]. |
| `dt` | Time since the previous sample [s]. |
| `g_nav` | Gravity in the navigation frame [m/s²] (default: (0, 0, +g), NED). |

Returns: The orientation estimate, body to navigation frame, as `orientation()` gives it.

- `step(accel, gyro, mag, dt, g_nav, m_nav);`: Runs one step with a magnetometer (NY = 6): integrates the gyroscope, then corrects with the accelerometer and the magnetometer.

```cpp
constexpr const Quaternion<T>& step(const Vec3<T>& accel,
                                    const Vec3<T>& gyro,
                                    const Vec3<T>& mag,
                                    T dt,
                                    const Vec3<T>& g_nav,
                                    const Vec3<T>& m_nav);
```

The magnetometer is compared with the whole vector `m_nav`, its dip and its magnitude included. Give the local field, in the magnetometer's units: a reference without the dip pulls the tilt. It has no default, since no field is right everywhere.

| Argument | Meaning |
| --- | --- |
| `accel` | Specific force in the body frame [m/s²]. |
| `gyro` | Angular rate in the body frame [rad/s]. |
| `mag` | Magnetic field in the body frame, in the units of `m_nav`. |
| `dt` | Time since the previous sample [s]. |
| `g_nav` | Gravity in the navigation frame [m/s²], such as `gravity_nav(NavFrame::NED, kStandardGravity<float>)`. |
| `m_nav` | Local magnetic field in the navigation frame, such as (20, 0, 45) µT in NED at a mid-latitude. |

Returns: The orientation estimate, body to navigation frame, as `orientation()` gives it.

- `as<U>();`: Converts the filter to scalar type U, with its state.

```cpp
template<typename U>
constexpr ESKFOrientationFilter<U, NY> as() const;
```

- `orientation();`: Returns the orientation estimate, body to navigation frame.

```cpp
constexpr const Quaternion<T>& orientation() const;
```

- `gyro_bias();`: Returns the estimate of the gyroscope's bias, in the body frame [rad/s].

```cpp
constexpr const Vec3<T>& gyro_bias() const;
```

- `valid();`: Returns true when the filter was built from a successful design, and its covariance is one.

```cpp
constexpr bool valid() const;
```

- `last_status();`: Returns what the last step did with its readings.

```cpp
constexpr UpdateStatus last_status() const;
```

Returns: `ok` when the last reading's update was taken. `refused` when that update was refused, when the accelerometer's reading was not finite, or when the whole step was refused. A reading that the accelerometer gate skips leaves the result of the update before it.

- `covariance();`: Returns the covariance of the error state: the orientation's error [rad], then the bias's [rad/s].

```cpp
constexpr const Matrix<NDX, NDX, T>& covariance() const;
```

- `process_noise_density();`: Returns the process-noise density on the error state's rate, which each step integrates over its dt.

```cpp
constexpr const Matrix<NDX, NDX, T>& process_noise_density() const;
```

- `measurement_noise();`: Returns the covariance of the readings: the accelerometer's, then the magnetometer's.

```cpp
constexpr const Matrix<NY, NY, T>& measurement_noise() const;
```

- `accel_gate();`: Returns the accelerometer gate, as a fraction of gravity (0: off).

```cpp
constexpr T accel_gate() const;
```

- `set_orientation(q);`: Overwrites the orientation estimate with `q`, body to navigation frame, normalized. The covariance stays.

```cpp
constexpr bool set_orientation(const Quaternion<T>& q);
```

Returns: True when it is in force. False, with nothing changed, for a q with an entry that is not finite or of norm 0.

- `set_gyro_bias(b);`: Overwrites the estimate of the gyroscope's bias [rad/s]. The covariance stays.

```cpp
constexpr bool set_gyro_bias(const Vec3<T>& b);
```

Returns: True when it is in force. False, with nothing changed, for an entry that is not finite.

- `set_accel_gate(gate);`: Sets how far the accelerometer's magnitude may be from gravity before its reading is skipped.

```cpp
constexpr bool set_accel_gate(T gate);
```

The reading is skipped when $\bigl|\,\|a_{\mathrm{meas}}\|/\|g_n\| - 1\bigr| > \gamma$. The gate does not apply to the magnetometer.

| Argument | Meaning |
| --- | --- |
| `gate` | γ, a fraction of gravity, finite and ≥ 0. 0, the value at construction, turns the gate off. |

Returns: True when it is in force. False, with nothing changed, for a γ that is negative or not finite.

- `set_covariance(P);`: Replaces the covariance of the error state, and forgets the last status.

```cpp
constexpr void set_covariance(const Matrix<NDX, NDX, T>& P);
```

With a matrix that is not positive semidefinite and finite, the filter is not `valid()` until it is given one that is.

| Argument | Meaning |
| --- | --- |
| `P` | The covariance of the orientation's error [rad], then of the bias's error [rad/s]. |

- `set_measurement_noise(R);`: Replaces the covariance of the readings.

```cpp
constexpr bool set_measurement_noise(const Matrix<NY, NY, T>& R);
```

| Argument | Meaning |
| --- | --- |
| `R` | The accelerometer's covariance [(m/s²)²], then the magnetometer's, in its reading's units. The entries between the two sensors are not used. |

Returns: True when it is in force. False, with nothing changed, for a matrix that is not positive semidefinite and finite.

- `reset(q0, b_g0, P0);`: Restarts the filter from an orientation, a gyroscope bias, and a covariance.

```cpp
constexpr bool reset(const Quaternion<T>& q0, const Vec3<T>& b_g0, const Matrix<NDX, NDX, T>& P0);
```

The noise and the accelerometer gate stay, and the last status is forgotten.

| Argument | Meaning |
| --- | --- |
| `q0` | Orientation, body to navigation frame, normalized here. |
| `b_g0` | Gyroscope bias [rad/s]. |
| `P0` | Covariance of the error state, as `set_covariance` takes it. |

Returns: True when the filter restarted. False, with nothing changed, for a q0 with an entry that is not finite or of norm 0, and for a bias with an entry that is not finite.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (default: float). |
| `NY` | Readings per sample: 3 for an accelerometer, 6 (the default) for an accelerometer and a magnetometer. A design's filter deduces it. |

## Algorithm

The filter holds the orientation $q$ and the bias $b_g$, and estimates their error $\delta x = [\delta\theta;\ \delta b_g]$ with an `ErrorStateKalmanFilter`. Each step does the following:

- It integrates $\omega = \omega_{\mathrm{meas}} - b_g$ into $q$, and propagates the covariance with $\delta\theta^+ \approx (I - [\omega]_\times \Delta t)\,\delta\theta - \Delta t\,\delta b_g$. The design's noise density is integrated over the step's own $\Delta t$.

- It corrects the tilt with the accelerometer, whose prediction is $-R(q)^\top g_n$, unless the gate skips the reading.

- With a magnetometer it then corrects with that reading, whose prediction is $R(q)^\top m_n$.

- After each correction it injects the error, $q \leftarrow q \otimes \exp(\delta\theta)$ and $b_g \leftarrow b_g + \delta b_g$, and resets the error state to zero.

## Compare with MATLAB®

Compare with MATLAB®'s imufilter (no magnetometer) and `ahrsfilter`, which are error-state Kalman filters too, and in NED by default, as this one is.

## References

- "Quaternion kinematics for the error-state Kalman filter" (Solà, 2017), §5–6

## See also

- `design::eskf_imu`
- `design::eskf_marg`
- `ErrorStateKalmanFilter`
