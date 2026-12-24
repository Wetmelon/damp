# InsNavigator

Runs a strapdown inertial navigator, which estimates position, velocity, orientation, and the IMU's biases from an IMU and aiding readings.

Header <damp/estimation/ins_eskf.hpp>, Category Attitude and navigation

## Description

Call `predict(imu, dt)` at every IMU sample, with the time since the previous one, and the update of each aiding reading when it arrives, in any order and at any rate:

```cpp
constexpr auto kDesign = design::ins_eskf({.gyro_density = 1e-3, .accel_density = 1e-2,
                                           .gyro_bias_walk = 1e-4, .accel_bias_walk = 1e-3,
                                           .position_std = 0.5});
static constinit InsNavigator nav{kDesign.as<float>()}; // in NED, the default
// each IMU sample:
nav.predict({.gyro = gyro, .accel = accel}, dt);
// each GNSS fix, in meters about an origin, the antenna at lever_arm from the IMU:
nav.update_position(ned_from_geodetic(fix, origin).as<float>(), lever_arm);
if (nav.last_status() == UpdateStatus::refused) { } // the reading was not taken

const InsState<float>& x = nav.state(); // x.p, x.v, x.q, x.b_g, x.b_a
const float            psi = nav.heading(); // [rad], from north toward east
```

The IMU sample (an `ImuSample`) is in the body frame: `gyro` in rad/s and `accel`, the specific force, in m/s². At rest and level the accelerometer reads (0, 0, +g) with the body's axes along ENU, and (0, 0, −g) with them along NED. The state (an `InsState`) holds the position `p` [m] and the velocity `v` [m/s] in the navigation frame, the orientation `q`, body to navigation, and the biases `b_g` [rad/s] and `b_a` [m/s²] in the body frame.

The navigation frame is a local level frame, NED by default or ENU, on a flat Earth: the Earth's rate and the curvature are not modeled. Between aiding readings the position drifts without bound.

A reading that is not finite, or whose innovation covariance is not positive definite, is refused: the estimate and its covariance stay as they were. So is an IMU sample that is not finite, or a dt that is negative or not finite.

The functions under Related functions, `ins_predict` and the `ins_update_*`, are the same steps on an `ErrorStateKalmanFilter<15, T>` and an `InsState` you hold yourself, to add a reading the navigator does not take.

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

- `as<U>();`: Converts the navigator to scalar type U, with its state.

```cpp
template<typename U>
constexpr InsNavigator<U> as() const;
```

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

- `state();`: Returns the state, writable in place. The covariance does not follow a change.

```cpp
constexpr InsState<T>& state();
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

- `valid();`: Returns true when the navigator runs: its design succeeded, or its covariances are positive semidefinite.

```cpp
constexpr bool valid() const;
```

- `last_status();`: Returns whether the last aiding reading was taken (`ok`) or refused (`refused`).

```cpp
constexpr UpdateStatus last_status() const;
```

A `predict` that is refused sets `refused` too, until the next aiding reading.

## Related functions

- `ins_predict(eskf, x, imu, dt, frame, g);`: Integrates one IMU sample into a state and propagates its error's covariance, for a filter you hold yourself.

```cpp
template<typename T = double>
constexpr void ins_predict(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                           InsState<T>& x,
                           const ImuSample<T>& imu,
                           T dt,
                           NavFrame frame,
                           T g = kStandardGravity<T>);
```

It is `InsNavigator::predict` on an `ErrorStateKalmanFilter` and an `InsState` of your own. An IMU sample or a `dt` that is not finite, or a negative `dt`, changes neither.

| Argument | Meaning |
| --- | --- |
| `eskf` | The 15-state error filter, with its process-noise density, such as one built from `design::ins_eskf`. |
| `x` | The state, which the strapdown mechanization moves over `dt`. |
| `imu` | The sample in the body frame: the angular rate [rad/s] and the specific force [m/s²]. |
| `dt` | Time since the previous sample [s], over which the density is integrated. |
| `frame` | Navigation frame, NED or ENU. |
| `g` | Magnitude of gravity [m/s²] (default: `kStandardGravity`). |

- `ins_aid_position(x, lever_body);`: Predicts the position of an antenna or a marker at a lever arm from the IMU.

```cpp
template<typename T = double>
constexpr Vec3<T> ins_aid_position(const InsState<T>& x, const Vec3<T>& lever_body = Vec3<T>{});
```

The prediction is $p + R(q)\,\ell$, the position the state puts the antenna at.

| Argument | Meaning |
| --- | --- |
| `x` | The state. |
| `lever_body` | Position of the antenna or the marker from the IMU, in the body frame [m] (default: 0). |

Returns: The antenna's position in the navigation frame [m].

- `heading_from_baseline_nav(baseline_nav, frame);`: Computes the heading of a baseline between two antennas, from north toward east, for `update_heading`.

```cpp
template<typename T = double>
constexpr T heading_from_baseline_nav(const Vec3<T>& baseline_nav, NavFrame frame);
```

| Argument | Meaning |
| --- | --- |
| `baseline_nav` | The secondary antenna's position less the primary's, in the navigation frame [m]. |
| `frame` | Navigation frame, NED or ENU. |

Returns: The heading [rad], in [−π, π]: 0 north and π/2 east.

- `ins_update_position(eskf, x, p_meas, R_pos, lever_body);`: Corrects a state with a position reading, y = p + R·ℓ with the lever arm ℓ, for a filter you hold yourself.

```cpp
template<typename T = double>
constexpr void ins_update_position(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                                   InsState<T>& x,
                                   const Vec3<T>& p_meas,
                                   const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
                                   const Vec3<T>& lever_body = Vec3<T>{});
```

It is `InsNavigator::update_position`. It returns nothing: the filter's `last_status()` says whether the reading was taken, and the state is corrected only when it was.

| Argument | Meaning |
| --- | --- |
| `eskf` | The 15-state error filter. |
| `x` | The state, corrected when the reading is taken. |
| `p_meas` | Position of the antenna or the marker, in the navigation frame [m]. |
| `R_pos` | Covariance of the reading [m²]. |
| `lever_body` | Position of the antenna or the marker from the IMU, in the body frame [m] (default: 0). |

- `ins_update_velocity(eskf, x, v_meas, R_vel);`: Corrects a state with a velocity reading at the IMU, for a filter you hold yourself.

```cpp
template<typename T = double>
constexpr void ins_update_velocity(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                                   InsState<T>& x,
                                   const Vec3<T>& v_meas,
                                   const Matrix<kInsMeasDim, kInsMeasDim, T>& R_vel);
```

It is `InsNavigator::update_velocity`. A lever arm is not modeled: take its velocity, the angular rate times the arm, off the reading first.

| Argument | Meaning |
| --- | --- |
| `eskf` | The 15-state error filter. |
| `x` | The state, corrected when the reading is taken. |
| `v_meas` | Velocity in the navigation frame [m/s]. |
| `R_vel` | Covariance of the reading [(m/s)²]. |

- `ins_update_zupt(eskf, x, R_zupt);`: Corrects a state with a velocity of zero while the IMU is known to be at rest (ZUPT), for a filter you hold yourself.

```cpp
template<typename T = double>
constexpr void ins_update_zupt(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                               InsState<T>& x,
                               const Matrix<kInsMeasDim, kInsMeasDim, T>& R_zupt);
```

It is `InsNavigator::update_zupt`.

| Argument | Meaning |
| --- | --- |
| `eskf` | The 15-state error filter. |
| `x` | The state, corrected when the reading is taken. |
| `R_zupt` | Covariance of the zero velocity [(m/s)²]. |

- `ins_update_heading(eskf, x, psi_meas, R_psi, frame, body_axis);`: Corrects a state with a heading reading, such as a dual-antenna baseline's or a compass's, for a filter you hold yourself.

```cpp
template<typename T = double>
constexpr void ins_update_heading(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                                  InsState<T>& x,
                                  T psi_meas,
                                  const Matrix<1, 1, T>& R_psi,
                                  NavFrame frame,
                                  const Vec3<T>& body_axis = Vec3<T>{T{1}, T{0}, T{0}});
```

It is `InsNavigator::update_heading`. The innovation, the reading less the heading of `body_axis` in the state, is wrapped to half a turn either way. A heading that is not finite is refused, as every reading is (`last_status()`).

| Argument | Meaning |
| --- | --- |
| `eskf` | The 15-state error filter. |
| `x` | The state, corrected when the reading is taken. |
| `psi_meas` | Heading of the body axis [rad], from north toward east, as `heading()` gives it. |
| `R_psi` | Variance of the reading [rad²], a 1×1 matrix. |
| `frame` | Navigation frame, NED or ENU. |
| `body_axis` | Direction of the antennas' baseline in the body frame, of any length (default: +x, forward). |

- `ins_update_orientation(eskf, x, q_meas, R_att);`: Corrects a state with an orientation reading, such as a motion-capture system's, for a filter you hold yourself.

```cpp
template<typename T = double>
constexpr void ins_update_orientation(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                                      InsState<T>& x,
                                      const Quaternion<T>& q_meas,
                                      const Matrix<3, 3, T>& R_att);
```

It is `InsNavigator::update_orientation`. The innovation is the rotation from the state's orientation to the reading, in the body frame, $\delta\theta = \log(q^{-1} \otimes q_{\mathrm{meas}})$. A reading that is not finite, or a quaternion of zeros, which is no orientation, is refused (`last_status()`).

| Argument | Meaning |
| --- | --- |
| `eskf` | The 15-state error filter. |
| `x` | The state, corrected when the reading is taken. |
| `q_meas` | Orientation, body to navigation frame, normalized here. |
| `R_att` | Covariance of its rotation error in the body frame [rad²]. |

- `ins_update_pose(eskf, x, p_meas, q_meas, R_pos, R_att, lever_body);`: Corrects a state with a position, then an orientation, such as a camera's pose, for a filter you hold yourself.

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

It is `InsNavigator::update_pose`. The lever arm applies to the position. A refused position stops the update, and the orientation is not used.

| Argument | Meaning |
| --- | --- |
| `eskf` | The 15-state error filter. |
| `x` | The state, corrected by each reading taken. |
| `p_meas` | Position of the marker, in the navigation frame [m]. |
| `q_meas` | Orientation, body to navigation frame. |
| `R_pos` | Covariance of the position [m²]. |
| `R_att` | Covariance of the orientation's rotation error in the body frame [rad²]. |
| `lever_body` | Position of the marker from the IMU, in the body frame [m] (default: 0). |

- `ins_update_pose_heading(eskf, x, p_meas, psi_meas, R_pos, R_psi, frame, lever_body, body_axis);`: Corrects a state with a position, then a heading, such as a dual-antenna GNSS receiver's, for a filter you hold yourself.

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

It is `InsNavigator::update_pose_heading`. A refused position stops the update, and the heading is not used.

| Argument | Meaning |
| --- | --- |
| `eskf` | The 15-state error filter. |
| `x` | The state, corrected by each reading taken. |
| `p_meas` | Position of the antenna, in the navigation frame [m]. |
| `psi_meas` | Heading of the body axis [rad], from north toward east. |
| `R_pos` | Covariance of the position [m²]. |
| `R_psi` | Variance of the heading [rad²], a 1×1 matrix. |
| `frame` | Navigation frame, NED or ENU. |
| `lever_body` | Position of the antenna from the IMU, in the body frame [m] (default: 0). |
| `body_axis` | Direction of the antennas' baseline in the body frame (default: +x, forward). |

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

## Compare with MATLAB®

Compare with MATLAB®'s insfilterErrorState and `insEKF`, which fuse an IMU with GNSS and other aiding readings, in NED by default too.

## References

- "Quaternion kinematics for the error-state Kalman filter" (Solà, 2017), §5–6
- "Principles of GNSS, Inertial, and Multisensor Integrated Navigation Systems" (Groves, 2013)

## See also

- `design::ins_eskf`
