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

#### Two gates

A step also takes an `InnovationGate`, `step(accel, gyro, mag, dt, gravity, field, {.max_nis = 11.34F})`. The two gates test different things, and both can be on:

| Gate | Tests | On | A reading past it |
| --- | --- | --- | --- |
| `set_accel_gate(gate)`, held by the filter | the accelerometer's magnitude against gravity, whatever the estimate | the accelerometer | is skipped before any update, and `last_status()` and `nis()` do not see it |
| `InnovationGate`, given to a step | the whole reading against its prediction, weighed by the covariance: its NIS | each of the two sensors | is `rejected`, and `nis()` gives its NIS |

The accelerometer gate comes first. It catches a body that accelerates, also while the estimate is still wrong. The innovation gate catches a reading of the right magnitude in the wrong direction, and a magnetometer near iron. Its threshold is a χ² quantile for 3 degrees of freedom, since the sensors are taken one after the other. An estimate that is wrong and sure of it rejects every good reading, so start from `align_orientation`, or leave the innovation gate out until the covariance has settled.

`nis()`, `log_likelihood()`, and `innovation()` read the last reading taken or rejected: the magnetometer's where there is one.

#### Refusals

A gyroscope reading or a dt that is not finite, or a negative dt, refuses the whole step: the estimate and its covariance are held. An accelerometer or magnetometer reading that is not finite is left out. `last_status()` is refused in each of these cases. An innovation gate whose threshold is not finite and positive refuses each reading.

A failed design does not compile when constant-evaluated, and the error names its status. At run time `valid()` is false and a step changes nothing.

## Designs

| Design | What it does |
| --- | --- |
| `eskf_imu` | Designs an attitude filter for an IMU without a magnetometer, which estimates an orientation and the gyroscope's bias with their covariance. |
| `eskf_marg` | Designs an attitude filter for an IMU with a magnetometer, which estimates an orientation and the gyroscope's bias with their covariance. |

## Construction

- `ESKFOrientationFilter();`: Constructs a filter with no design, which is not `valid()` until it is assigned one.

```cpp
constexpr ESKFOrientationFilter();
```

- `ESKFOrientationFilter(result);`: Constructs the filter from its design, in any scalar, at the identity with no bias.

```cpp
template<typename U>
constexpr ESKFOrientationFilter(const design::ESKFResult<NDX, NY, U>& result);
```

A failed design does not compile when constant-evaluated, and the error names its status. At run time `valid()` is false and a step changes nothing.

| Argument | Meaning |
| --- | --- |
| `result` | The design, from `design::eskf_imu` or `design::eskf_marg`. |

- `ESKFOrientationFilter(other);`: Constructs the same filter in another scalar, with its state, accelerometer gate, last status, and innovation.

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

- `step(accel, gyro, dt, gate, g_nav);`: Runs one step without a magnetometer (NY = 3), with the accelerometer's reading left out when its NIS passes the gate's threshold.

```cpp
constexpr const Quaternion<T>& step(const Vec3<T>& accel,
                                    const Vec3<T>& gyro,
                                    T dt,
                                    const design::InnovationGate<T>& gate,
                                    const Vec3<T>& g_nav = gravity_nav(NavFrame::NED, kStandardGravity<T>));
```

The gyroscope is integrated either way. `last_status()` is `rejected` for a reading past the gate. The filter's accelerometer gate, `set_accel_gate`, is tested first.

| Argument | Meaning |
| --- | --- |
| `accel` | Specific force in the body frame [m/s²]. |
| `gyro` | Angular rate in the body frame [rad/s]. |
| `dt` | Time since the previous sample [s]. |
| `gate` | The largest NIS taken, a χ² quantile for 3 degrees of freedom: `{.max_nis = 11.34F}` rejects 1 % of good readings. |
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

- `step(accel, gyro, mag, dt, g_nav, m_nav, gate);`: Runs one step with a magnetometer (NY = 6), with each sensor's reading left out when its NIS passes the gate's threshold.

```cpp
constexpr const Quaternion<T>& step(const Vec3<T>& accel,
                                    const Vec3<T>& gyro,
                                    const Vec3<T>& mag,
                                    T dt,
                                    const Vec3<T>& g_nav,
                                    const Vec3<T>& m_nav,
                                    const design::InnovationGate<T>& gate);
```

The gyroscope is integrated either way, and a sensor whose reading passes still corrects. `last_status()` is `rejected` when either was past the gate. The filter's accelerometer gate, `set_accel_gate`, is tested first.

| Argument | Meaning |
| --- | --- |
| `accel` | Specific force in the body frame [m/s²]. |
| `gyro` | Angular rate in the body frame [rad/s]. |
| `mag` | Magnetic field in the body frame, in the units of `m_nav`. |
| `dt` | Time since the previous sample [s]. |
| `g_nav` | Gravity in the navigation frame [m/s²]. |
| `m_nav` | Local magnetic field in the navigation frame. |
| `gate` | The largest NIS taken of each sensor's reading, a χ² quantile for 3 degrees of freedom: `{.max_nis = 11.34F}` rejects 1 % of good readings. |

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

Returns: `ok` when every reading the step looked at corrected the estimate. `refused` when one of them was refused or was not finite, or when the whole step was refused. `rejected` when an `InnovationGate` rejected one of them, and the other still corrected. A reading that the accelerometer gate skips is not looked at: without a magnetometer it leaves the result of the update before it.

- `innovation();`: Returns the innovation of the last reading taken or rejected, the reading `nis()` is of: 0 before any.

```cpp
constexpr const ColVec<3, T>& innovation() const;
```

It is the reading less its prediction in the body frame, the magnetometer's where there is one, in its units.

- `nis();`: Returns the normalized innovation squared νᵀ·S⁻¹·ν of the last reading taken or rejected, S = H·P·Hᵀ + R: 0 before any.

```cpp
constexpr T nis() const;
```

- `log_likelihood();`: Returns the Gaussian log-likelihood of the last reading taken or rejected, −½(NIS + log det S + 3·log 2π): 0 before any.

```cpp
constexpr T log_likelihood() const;
```

- `covariance();`: Returns the covariance of the error state: the orientation's error [rad], then the bias's [rad/s].

```cpp
constexpr const Matrix<NDX, NDX, T>& covariance() const;
```

- `process_noise();`: Returns the process noise, a density on the error state's rate, which each step integrates over its dt.

```cpp
constexpr const Matrix<NDX, NDX, T>& process_noise() const;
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

The reading is skipped when $\bigl|\,\|a_{\mathrm{meas}}\|/\|g_n\| - 1\bigr| > \gamma$. The gate does not apply to the magnetometer. It reads the magnitude alone, not the estimate. An `InnovationGate` given to `step` tests the whole reading against its prediction, after this one.

| Argument | Meaning |
| --- | --- |
| `gate` | γ, a fraction of gravity, finite and ≥ 0. 0, the value at construction, turns the gate off. |

Returns: True when it is in force. False, with nothing changed, for a γ that is negative or not finite.

- `set_covariance(P);`: Replaces the covariance of the error state, and forgets the last status and the last reading's innovation and NIS.

```cpp
constexpr bool set_covariance(const Matrix<NDX, NDX, T>& P);
```

| Argument | Meaning |
| --- | --- |
| `P` | The covariance of the orientation's error [rad], then of the bias's error [rad/s]. |

Returns: True when it is in force. False, with nothing changed, for a matrix that is not symmetric, positive semidefinite, and finite.

- `set_process_noise(Q);`: Replaces the process noise.

```cpp
constexpr bool set_process_noise(const Matrix<NDX, NDX, T>& Q);
```

| Argument | Meaning |
| --- | --- |
| `Q` | A density on the error state's rate: the orientation's error [rad²/s], then the bias's [(rad/s)²/s]. |

Returns: True when it is in force. False, with nothing changed, for a matrix that is not positive semidefinite and finite.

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

The noise and the accelerometer gate stay. The last status and the last reading's innovation and NIS are forgotten.

| Argument | Meaning |
| --- | --- |
| `q0` | Orientation, body to navigation frame, normalized here. |
| `b_g0` | Gyroscope bias [rad/s]. |
| `P0` | Covariance of the error state, as `set_covariance` takes it. |

Returns: True when the filter restarted. False, with nothing changed, for a q0 with an entry that is not finite or of norm 0, for a bias with an entry that is not finite, and for a P0 `set_covariance` refuses.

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
