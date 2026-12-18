# InsNavigator

Runs a strapdown inertial navigator, which estimates position, velocity, orientation, and the IMU's biases from an IMU and aiding readings.

Header <damp/estimation/ins_eskf.hpp>, Category Attitude and navigation

## Description

Call `predict(imu, dt)` at every IMU sample, with the time since the previous one, and the update of each aiding reading when it arrives, in any order and at any rate:

```cpp
constexpr auto kDesign = design::ins_eskf({.gyro_density = 1e-3, .accel_density = 1e-2,
                                           .gyro_bias_walk = 1e-4, .accel_bias_walk = 1e-3,
                                           .position_std = 0.5});
static constinit InsNavigator nav{kDesign.as<float>(), NavFrame::ENU};
// each IMU sample:
nav.predict({.gyro = gyro, .accel = accel}, dt);
// each aiding reading:
nav.update_position(p_gnss, lever_arm);
if (nav.last_status() == UpdateStatus::refused) { } // the reading was not taken

const InsState<float>& x = nav.state(); // x.p, x.v, x.q, x.b_g, x.b_a
```

The IMU sample (an `ImuSample`) is in the body frame: `gyro` in rad/s and `accel`, the specific force, in m/s². At rest and level the accelerometer reads (0, 0, +g) with the body's axes along ENU, and (0, 0, −g) with them along NED. The state (an `InsState`) holds the position `p` [m] and the velocity `v` [m/s] in the navigation frame, the orientation `q`, body to navigation, and the biases `b_g` [rad/s] and `b_a` [m/s²] in the body frame.

The navigation frame is a local level frame, NED by default or ENU, on a flat Earth: the Earth's rate and the curvature are not modeled. Between aiding readings the position drifts without bound.

A reading that is not finite, or whose innovation covariance is not positive definite, is refused: the estimate and its covariance stay as they were. So is an IMU sample that is not finite, or a dt that is negative or not finite.

`valid()` is false for a navigator built from a failed design, or from a noise density, an initial covariance, or a position covariance that is not positive semidefinite and finite. None of these compiles when constant-evaluated. At run time the navigator then changes nothing and refuses every reading.

## Designs

| Design | What it does |
| --- | --- |
| `ins_eskf` | Designs the filter of a strapdown inertial navigator, which estimates position, velocity, orientation, and the IMU's biases. |

## Construction

- `InsNavigator();`: Constructs a navigator with no design, which is not `valid()` until it is assigned one.

```cpp
constexpr InsNavigator();
```

- `InsNavigator(design, frame, g);`: Constructs the navigator from its design, in any scalar, at the origin, at rest, and at the identity.

```cpp
template<typename U>
constexpr InsNavigator(const design::ESKFResult<kInsErrorDim, kInsMeasDim, U>& design,
                       NavFrame frame = NavFrame::NED,
                       T g = kStandardGravity<T>);
```

A failed design does not compile when constant-evaluated, and the error names its status. At run time the navigator is not `valid()`.

| Argument | Meaning |
| --- | --- |
| `design` | The design, from `design::ins_eskf`. |
| `frame` | Navigation frame, which sets the direction of gravity and the heading (default: NED). |
| `g` | Magnitude of gravity [m/s²] (default: 9.80665). |

- `InsNavigator(config, R_position, frame, g);`: Constructs the navigator from the covariances themselves, without a design.

```cpp
constexpr InsNavigator(const ErrorStateKalmanFilterConfig<kInsErrorDim, T>& config,
                       const Matrix<kInsMeasDim, kInsMeasDim, T>& R_position,
                       NavFrame frame = NavFrame::NED,
                       T g = kStandardGravity<T>);
```

A matrix that is not positive semidefinite and finite does not compile when constant-evaluated. At run time the navigator is not `valid()`.

| Argument | Meaning |
| --- | --- |
| `config` | Process-noise density Qc on the rate of the error state, and its initial covariance P0. |
| `R_position` | Covariance of a position reading [m²], the default of `update_position`. |
| `frame` | Navigation frame, which sets the direction of gravity and the heading (default: NED). |
| `g` | Magnitude of gravity [m/s²] (default: 9.80665). |

- `InsNavigator(other);`: Constructs the same navigator in another scalar, with its state, covariance, and last status.

```cpp
template<typename U>
constexpr InsNavigator(const InsNavigator<U>& other);
```

## Object functions

- `predict(imu, dt);`: Integrates one IMU sample into the state and propagates the covariance over `dt`.

```cpp
constexpr void predict(const ImuSample<T>& imu, T dt);
```

A sample that is not finite, a `dt` that is negative or not finite, or any sample on a navigator that is not `valid()`, is refused: the state and the covariance are held, and `last_status()` is refused until the next aiding reading.

| Argument | Meaning |
| --- | --- |
| `imu` | The sample in the body frame: the angular rate [rad/s] and the specific force [m/s²], as read. |
| `dt` | Time since the previous sample [s]. |

- `valid();`: Returns true when the navigator runs: its design succeeded, or its covariances are positive semidefinite.

```cpp
constexpr bool valid() const;
```

- `last_status();`: Returns whether the last aiding reading was taken (`ok`) or refused (`refused`).

```cpp
constexpr UpdateStatus last_status() const;
```

A `predict` that is refused sets `refused` too, until the next aiding reading.

- `update_position(p_meas, lever_body);`: Corrects the state with a position reading, with the design's covariance.

```cpp
constexpr void update_position(const Vec3<T>& p_meas, const Vec3<T>& lever_body = Vec3<T>{});
```

| Argument | Meaning |
| --- | --- |
| `p_meas` | Position of the antenna or the marker, in the navigation frame [m]. |
| `lever_body` | Position of the antenna or the marker from the IMU, in the body frame [m] (default: 0). |

- `update_position(p_meas, R_pos, lever_body);`: Corrects the state with a position reading that has a covariance of its own.

```cpp
constexpr void update_position(const Vec3<T>& p_meas,
                               const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
                               const Vec3<T>& lever_body = Vec3<T>{});
```

| Argument | Meaning |
| --- | --- |
| `p_meas` | Position of the antenna or the marker, in the navigation frame [m]. |
| `R_pos` | Covariance of the reading [m²]. |
| `lever_body` | Position of the antenna or the marker from the IMU, in the body frame [m] (default: 0). |

- `update_velocity(v_meas, R_vel);`: Corrects the state with a velocity reading at the IMU.

```cpp
constexpr void update_velocity(const Vec3<T>& v_meas,
                               const Matrix<kInsMeasDim, kInsMeasDim, T>& R_vel);
```

A lever arm is not modeled: take its velocity, the angular rate times the arm, off the reading first.

| Argument | Meaning |
| --- | --- |
| `v_meas` | Velocity in the navigation frame [m/s]. |
| `R_vel` | Covariance of the reading [(m/s)²]. |

- `update_zupt(R_zupt);`: Corrects the state with a velocity of zero, while the IMU is known to be at rest.

```cpp
constexpr void update_zupt(const Matrix<kInsMeasDim, kInsMeasDim, T>& R_zupt);
```

| Argument | Meaning |
| --- | --- |
| `R_zupt` | Covariance of the zero velocity [(m/s)²]. |

- `update_heading(psi_meas, R_psi, body_axis);`: Corrects the state with a heading reading, such as a dual-antenna baseline's or a compass's.

```cpp
constexpr void update_heading(T psi_meas,
                              const Matrix<1, 1, T>& R_psi,
                              const Vec3<T>& body_axis = Vec3<T>{T{1}, T{0}, T{0}});
```

The innovation is wrapped to half a turn either way. While the axis points near the vertical its heading carries no information, and the reading corrects nothing.

| Argument | Meaning |
| --- | --- |
| `psi_meas` | Heading of the body axis [rad], from north toward east, as `heading()` gives it. |
| `R_psi` | Variance of the reading [rad²], a 1×1 matrix. |
| `body_axis` | Direction of the antennas' baseline in the body frame, of any length (default: +x, forward). |

- `update_orientation(q_meas, R_att);`: Corrects the state with an orientation reading, such as a motion-capture system's.

```cpp
constexpr void update_orientation(const Quaternion<T>& q_meas, const Matrix<3, 3, T>& R_att);
```

A quaternion of zeros is refused, as a reading that is not finite is.

| Argument | Meaning |
| --- | --- |
| `q_meas` | Orientation, body to navigation frame, normalized here. |
| `R_att` | Covariance of its rotation error in the body frame [rad²]. |

- `update_pose(p_meas, q_meas, R_pos, R_att, lever_body);`: Corrects the state with a position, then an orientation, such as a camera's pose.

```cpp
constexpr void update_pose(const Vec3<T>& p_meas,
                           const Quaternion<T>& q_meas,
                           const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
                           const Matrix<3, 3, T>& R_att,
                           const Vec3<T>& lever_body = Vec3<T>{});
```

A refused position stops the update, and the orientation is not used.

| Argument | Meaning |
| --- | --- |
| `p_meas` | Position of the marker, in the navigation frame [m]. |
| `q_meas` | Orientation, body to navigation frame. |
| `R_pos` | Covariance of the position [m²]. |
| `R_att` | Covariance of the orientation's rotation error in the body frame [rad²]. |
| `lever_body` | Position of the marker from the IMU, in the body frame [m] (default: 0). |

- `update_pose_heading(p_meas, psi_meas, R_pos, R_psi, lever_body, body_axis);`: Corrects the state with a position, then a heading, such as a dual-antenna GNSS receiver's.

```cpp
constexpr void update_pose_heading(const Vec3<T>& p_meas,
                                   T psi_meas,
                                   const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
                                   const Matrix<1, 1, T>& R_psi,
                                   const Vec3<T>& lever_body = Vec3<T>{},
                                   const Vec3<T>& body_axis = Vec3<T>{T{1}, T{0}, T{0}});
```

A refused position stops the update, and the heading is not used.

| Argument | Meaning |
| --- | --- |
| `p_meas` | Position of the antenna, in the navigation frame [m]. |
| `psi_meas` | Heading of the body axis [rad], from north toward east. |
| `R_pos` | Covariance of the position [m²]. |
| `R_psi` | Variance of the heading [rad²], a 1×1 matrix. |
| `lever_body` | Position of the antenna from the IMU, in the body frame [m] (default: 0). |
| `body_axis` | Direction of the antennas' baseline in the body frame (default: +x, forward). |

- `state();`: Returns the state: orientation, velocity, position, and the two biases.

```cpp
constexpr const InsState<T>& state() const;
```

- `state();`: Returns the state, writable in place. The covariance does not follow a change.

```cpp
constexpr InsState<T>& state();
```

- `filter();`: Returns the error-state filter, whose `covariance()` is that of the orientation's, velocity's, position's, and two biases' errors.

```cpp
constexpr auto& filter() const;
```

- `filter();`: Returns the error-state filter, writable in place.

```cpp
constexpr auto& filter();
```

- `frame();`: Returns the navigation frame, NED or ENU.

```cpp
constexpr NavFrame frame() const;
```

- `gravity();`: Returns the magnitude of gravity [m/s²].

```cpp
constexpr T gravity() const;
```

- `heading(body_axis);`: Returns the horizontal heading of a body axis [rad], from north toward east.

```cpp
constexpr T heading(const Vec3<T>& body_axis = Vec3<T>{T{1}, T{0}, T{0}}) const;
```

| Argument | Meaning |
| --- | --- |
| `body_axis` | Direction in the body frame, of any length (default: +x, forward). |

- `set_state(x);`: Overwrites the state. The covariance stays.

```cpp
constexpr void set_state(const InsState<T>& x);
```

- `set_frame(frame);`: Changes the navigation frame. The state is not converted to it.

```cpp
constexpr void set_frame(NavFrame frame);
```

- `reset(x0, P0);`: Restarts the navigator from a state and a covariance, and forgets the last status.

```cpp
constexpr void reset(const InsState<T>& x0, const Matrix<kInsErrorDim, kInsErrorDim, T>& P0);
```

The noise, the frame, and the gravity stay. A covariance that is not positive semidefinite and finite leaves the navigator not `valid()` until a reset with one that is.

| Argument | Meaning |
| --- | --- |
| `x0` | The state. |
| `P0` | Covariance of its error: orientation, velocity, position, gyroscope bias, accelerometer bias. |

- `as();`: Converts the navigator to scalar type U, with its state.

```cpp
template<typename U>
constexpr InsNavigator<U> as() const;
```

## Related functions

- `ins_error_jacobian(q, omega, a_b, dt);`: Computes the transition of the 15-state error over one IMU step, on its sparsity pattern.

```cpp
template<typename T = double>
constexpr PatternMatrix<kInsTransitionPattern, T> ins_error_jacobian(
    const Quaternion<T>& q,
    const Vec3<T>& omega,
    const Vec3<T>& a_b,
    T dt);
```

First-order $F_d = I + F_c\,\Delta t$ (flat Earth). Valid when $\|\omega\|\Delta t \ll 1$ (typical IMU rates). Attitude block is $I-[\omega]_\times\Delta t$; for large steps prefer smaller `dt`. The noise input is the identity, so it is not returned: the design's density is on δẋ directly (`design::ins_eskf`), and the predict integrates it over the same dt.

| Argument | Meaning |
| --- | --- |
| `q` | nominal body→nav quaternion (before or after step; consistent use is fine for small dt). |
| `omega` | bias-corrected body rate [rad/s]. |
| `a_b` | bias-corrected body specific force [m/s²]. |
| `dt` | [s]. |

Returns: F (15×15) on kInsTransitionPattern; `.to_matrix()` for the dense one

- `ins_inject(x, dx);`: Adds the error state δx to the nominal INS state (right-multiplicative q).

```cpp
template<typename T = double>
constexpr PatternMatrix<kInsResetPattern, T> ins_inject(
    InsState<T>& x,
    const ColVec<kInsErrorDim, T>& dx);
```

| Argument | Meaning |
| --- | --- |
| `x` | nominal state (modified). |
| `dx` | error state from the filter. |

Returns: reset Jacobian G for `ErrorStateKalmanFilter::reset_error_state`

- `ins_predict(eskf, x, imu, dt, frame, g);`: Integrates one IMU sample into the nominal state and propagates the error covariance.

```cpp
template<typename T = double>
constexpr void ins_predict(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                           InsState<T>& x,
                           const ImuSample<T>& imu,
                           T dt,
                           NavFrame frame,
                           T g = kStandardGravity<T>);
```

An IMU sample or a `dt` that is not finite, or a negative `dt`, changes neither.

| Argument | Meaning |
| --- | --- |
| `eskf` | 15-state filter (its density Q_c set). |
| `x` | nominal INS state (updated by mechanization). |
| `imu` | body-frame IMU sample. |
| `dt` | [s] the IMU sample's interval; the density is integrated over it. |
| `frame` | NED or ENU. |
| `g` | gravity magnitude. |

- `ins_apply_correction(eskf, x);`: Adds the filter's correction to `x` and resets the error state.

```cpp
template<typename T = double>
constexpr void ins_apply_correction(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf, InsState<T>& x);
```

- `ins_aid_position(x, lever_body);`: Predicts the position of an antenna or a marker at a lever arm in the body frame.

```cpp
template<typename T = double>
constexpr Vec3<T> ins_aid_position(const InsState<T>& x, const Vec3<T>& lever_body = Vec3<T>{});
```

$p_{\mathrm{aid}} = p + R(q)\, \ell_{\mathrm{body}}$

- `ins_heading(x, frame, body_axis);`: Computes the horizontal heading [rad] of a body axis, from north toward east.

```cpp
template<typename T = double>
constexpr T ins_heading(const InsState<T>& x,
                        NavFrame frame,
                        const Vec3<T>& body_axis = Vec3<T>{T{1}, T{0}, T{0}});
```

Default body axis is +x (vehicle forward). Dual-antenna baseline should match the body vector used here (see `heading_from_baseline_nav`).

| Argument | Meaning |
| --- | --- |
| `x` | nominal state. |
| `frame` | NED or ENU (defines atan2 axes). |
| `body_axis` | unit (or any non-zero) direction in the body frame. |

- `heading_from_baseline_nav(baseline_nav, frame);`: Computes the heading [rad] of a baseline between two antennas, from north toward east.

```cpp
template<typename T = double>
constexpr T heading_from_baseline_nav(const Vec3<T>& baseline_nav, NavFrame frame);
```

| Argument | Meaning |
| --- | --- |
| `baseline_nav` | `p_secondary` − `p_primary` in the nav frame (along the body baseline). |
| `frame` | NED or ENU. |

- `ins_update_position(eskf, x, p_meas, R_pos, lever_body);`: Corrects the state with a position reading, y = p + R·ℓ with the lever arm ℓ.

```cpp
template<typename T = double>
constexpr void ins_update_position(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                                   InsState<T>& x,
                                   const Vec3<T>& p_meas,
                                   const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
                                   const Vec3<T>& lever_body = Vec3<T>{});
```

Returns nothing: `eskf`'s `last_status()` says whether the reading was taken, and `x` is corrected only when it was.

| Argument | Meaning |
| --- | --- |
| `eskf` | filter. |
| `x` | nominal state (corrected on success). |
| `p_meas` | measured position of the antenna / marker (nav frame). |
| `R_pos` | 3×3 measurement covariance. |
| `lever_body` | body-frame lever-arm from IMU origin to the antenna (default zero). |

- `ins_update_velocity(eskf, x, v_meas, R_vel);`: Corrects the state with a velocity reading at the IMU's origin (no lever arm).

```cpp
template<typename T = double>
constexpr void ins_update_velocity(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                                   InsState<T>& x,
                                   const Vec3<T>& v_meas,
                                   const Matrix<kInsMeasDim, kInsMeasDim, T>& R_vel);
```

$H$ selects $\delta v$ only. Body-lever / $\omega\times R\ell$ is not modeled.

- `ins_update_zupt(eskf, x, R_zupt);`: Corrects the state with a velocity of zero, while the IMU is known to be at rest (ZUPT).

```cpp
template<typename T = double>
constexpr void ins_update_zupt(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                               InsState<T>& x,
                               const Matrix<kInsMeasDim, kInsMeasDim, T>& R_zupt);
```

- `ins_update_heading(eskf, x, psi_meas, R_psi, frame, body_axis);`: Corrects the state with a heading reading, such as a dual-antenna baseline's or a compass's.

```cpp
template<typename T = double>
constexpr void ins_update_heading(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                                  InsState<T>& x,
                                  T psi_meas,
                                  const Matrix<1, 1, T>& R_psi,
                                  NavFrame frame,
                                  const Vec3<T>& body_axis = Vec3<T>{T{1}, T{0}, T{0}});
```

Innovation is the wrapped heading residual. Jacobian couples into $\delta\theta$ via the body baseline direction (default body +x). A heading that is not finite is refused, as every reading is (`last_status()`); it is checked before the wrap, which may make a number of it.

| Argument | Meaning |
| --- | --- |
| `eskf` | filter. |
| `x` | nominal state. |
| `psi_meas` | measured heading [rad] (same convention as `ins_heading`). |
| `R_psi` | 1×1 heading variance [rad²]. |
| `frame` | NED or ENU. |
| `body_axis` | body direction of the antenna baseline. |

- `ins_update_orientation(eskf, x, q_meas, R_att);`: Corrects the state with an orientation reading, a body→nav quaternion.

```cpp
template<typename T = double>
constexpr void ins_update_orientation(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                                      InsState<T>& x,
                                      const Quaternion<T>& q_meas,
                                      const Matrix<3, 3, T>& R_att);
```

Right-multiplicative residual: $\delta\theta = \log(q^{-1} \otimes q_{\mathrm{meas}})$. A reading that is not finite, or a zero quaternion, which is no attitude, is refused (`last_status()`): its logarithm may come out as 0, the residual of an exact match.

| Argument | Meaning |
| --- | --- |
| `eskf` | INS error-state filter (updated in place). |
| `x` | nominal INS state (corrected after a successful update). |
| `q_meas` | measured body→nav quaternion. |
| `R_att` | 3×3 attitude measurement covariance [rad²]. |

- `ins_update_pose(eskf, x, p_meas, q_meas, R_pos, R_att, lever_body);`: Corrects the state with a pose reading: the position, then the orientation.

```cpp
template<typename T = double>
constexpr void ins_update_pose(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                               InsState<T>& x,
                               const Vec3<T>& p_meas,
                               const Quaternion<T>& q_meas,
                               const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
                               const Matrix<3, 3, T>& R_att,
                               const Vec3<T>& lever_body = Vec3<T>{});
```

Use it for the absolute pose of a camera or a motion-capture system. The lever arm applies to the position. A refused position stops the update.

- `ins_update_pose_heading(eskf, x, p_meas, psi_meas, R_pos, R_psi, frame, lever_body, body_axis);`: Corrects the state with a position, then a heading. A refused position stops the update.

```cpp
template<typename T = double>
constexpr void ins_update_pose_heading(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                                       InsState<T>& x,
                                       const Vec3<T>& p_meas,
                                       T psi_meas,
                                       const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
                                       const Matrix<1, 1, T>& R_psi,
                                       NavFrame frame,
                                       const Vec3<T>& lever_body = Vec3<T>{},
                                       const Vec3<T>& body_axis = Vec3<T>{T{1}, T{0}, T{0}});
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (default: float). |

## Algorithm

The navigator integrates the nominal state with $\omega = \omega_m - b_g$, $a_b = a_m - b_a$, and $a_n = R(q)\,a_b + g_n$:

$$
p \leftarrow p + v\,\Delta t + \tfrac12 a_n \Delta t^2, \qquad
   v \leftarrow v + a_n \Delta t, \qquad
   q \leftarrow q \otimes \bigl(1,\ \tfrac12 \omega \Delta t\bigr),
$$

with q then normalized. An `ErrorStateKalmanFilter` estimates the error $\delta x = [\delta\theta;\ \delta v;\ \delta p;\ \delta b_g;\ \delta b_a]$ on the first-order transition $F = I + F_c \Delta t$ of

$$
\dot{\delta\theta} = -[\omega]_\times \delta\theta - \delta b_g, \qquad
   \dot{\delta v} = -R\,[a_b]_\times \delta\theta - R\,\delta b_a, \qquad
   \dot{\delta p} = \delta v ,
$$

with the biases constant but for their walk. Each reading corrects the error, which is added to the nominal state and reset to zero.

## References

- "Quaternion kinematics for the error-state Kalman filter" (Solà, 2017), §5–6
- "Principles of GNSS, Inertial, and Multisensor Integrated Navigation Systems" (Groves, 2013)

## See also

- `design::ins_eskf`
