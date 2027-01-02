# INSNavigator

Runs a strapdown inertial navigator, which estimates position, velocity, orientation, and the IMU's biases from an IMU and aiding readings.

Header <damp/estimation/ins_eskf.hpp>, Category Attitude and navigation

## Description

Call `predict(imu, dt)` at every IMU sample, with the time since the previous one, and the update of each aiding reading when it arrives, in any order and at any rate:

```cpp
constexpr auto kDesign = design::ins_eskf({.gyro_density = 1e-3, .accel_density = 1e-2,
                                           .gyro_bias_walk = 1e-4, .accel_bias_walk = 1e-3,
                                           .position_std = 0.5});
static constinit INSNavigator nav{kDesign.as<float>()}; // in NED, the default
// each IMU sample:
nav.predict({.gyro = gyro, .accel = accel}, dt);
// each GNSS fix, in meters about an origin, the antenna at lever_arm from the IMU:
nav.update_position(ned_from_geodetic(fix, origin).as<float>(), lever_arm);
if (nav.last_status() != UpdateStatus::ok) { } // the reading was not taken

const INSState<float>& x = nav.state(); // x.p, x.v, x.q, x.b_g, x.b_a
const float            psi = nav.heading(); // [rad], from north toward east
```

The IMU sample (an `IMUSample`) is in the body frame: `gyro` in rad/s and `accel`, the specific force, in m/s². At rest and level the accelerometer reads (0, 0, +g) with the body's axes along ENU, and (0, 0, −g) with them along NED. The state (an `INSState`) holds the position `p` [m] and the velocity `v` [m/s] in the navigation frame, the orientation `q`, body to navigation, and the biases `b_g` [rad/s] and `b_a` [m/s²] in the body frame.

The navigation frame is a local level frame, NED by default or ENU, on a flat Earth: the Earth's rate and the curvature are not modeled. Between aiding readings the position drifts without bound.

A reading that is not finite, or whose innovation covariance is not positive definite, is refused: the estimate and its covariance stay as they were. So is an IMU sample that is not finite, or a dt that is negative or not finite.

Every update takes an `InnovationGate` after its reading's covariance, or after the reading where the covariance is the design's: `nav.update_position(p, {.max_nis = 11.34F}, lever_arm)`. A reading whose normalized innovation squared passes it, such as a GNSS multipath jump, is `rejected`, and nothing changed. The threshold is a χ² quantile for the reading's size: 11.34 rejects 1 % of good readings of 3 entries, and 6.63 of a heading. `nis()`, `log_likelihood()`, and `innovation()` read the last reading taken or rejected. A filter that is wrong and sure of it rejects every good reading, so give the start-up its real uncertainty, and after a run of rejections restart it with `reset(x0, P0)`.

A reading is applied to the state as it is now. For one that arrives late, such as a GNSS fix 50 to 200 ms after its epoch, run the navigator in a `DelayedINSNavigator`.

The functions under Related functions, `ins_predict` and the `ins_update_*`, are the same steps on an `ErrorStateKalmanFilter<15, T>` and an `INSState` you hold yourself, to add a reading the navigator does not take.

`valid()` is false for a navigator built from a failed design, or from a noise density, an initial covariance, or a position covariance that is not positive semidefinite and finite. None of these compiles when constant-evaluated. At run time the navigator then changes nothing and refuses every reading.

## Designs

| Design | What it does |
| --- | --- |
| `ins_eskf` | Designs the filter of a strapdown inertial navigator, which estimates position, velocity, orientation, and the IMU's biases. |

## Construction

- `INSNavigator();`: Constructs a navigator with no design, which is not `valid()` until it is assigned one.

```cpp
constexpr INSNavigator();
```

- `INSNavigator(result, frame, g);`: Constructs the navigator from its design, in any scalar, at the origin, at rest, and at the identity.

```cpp
template<typename U>
constexpr INSNavigator(const design::ESKFResult<kInsErrorDim, kInsMeasDim, U>& result,
                       NavFrame frame = NavFrame::NED,
                       T g = kStandardGravity<T>);
```

A failed design does not compile when constant-evaluated, and the error names its status. At run time the navigator is not `valid()`.

| Argument | Meaning |
| --- | --- |
| `result` | The design, from `design::ins_eskf`. |
| `frame` | Navigation frame, which sets the direction of gravity and the heading (default: NED). |
| `g` | Magnitude of gravity [m/s²] (default: 9.80665). |

- `INSNavigator(noise, start, frame, g);`: Constructs the navigator from the covariances themselves, without a design.

```cpp
constexpr INSNavigator(const design::KalmanNoise<kInsErrorDim, kInsMeasDim, T>& noise,
                       const design::InitialCovariance<kInsErrorDim, T>& start,
                       NavFrame frame = NavFrame::NED,
                       T g = kStandardGravity<T>);
```

`INSNavigator nav{design::KalmanNoise{.Q = Qc, .R = R_pos}, design::InitialCovariance{.P0 = P0}}`. The start is required, as no covariance of a position suits every navigator.

A matrix that is not positive semidefinite and finite does not compile when constant-evaluated. At run time the navigator is not `valid()`.

| Argument | Meaning |
| --- | --- |
| `noise` | The noise: Q a density on the rate of the error state, and R the covariance of a position reading [m²], the default of `update_position`. |
| `start` | The covariance of the error state at the start: the orientation's, the velocity's, the position's, and the two biases'. |
| `frame` | Navigation frame, which sets the direction of gravity and the heading (default: NED). |
| `g` | Magnitude of gravity [m/s²] (default: 9.80665). |

- `INSNavigator(other);`: Constructs the same navigator in another scalar, with its state, covariance, last status, and innovation.

```cpp
template<typename U>
constexpr INSNavigator(const INSNavigator<U>& other);
```

## Object functions

- `predict(imu, dt);`: Integrates one IMU sample into the state and propagates the covariance over `dt`.

```cpp
constexpr void predict(const IMUSample<T>& imu, T dt);
```

A sample that is not finite, a `dt` that is negative or not finite, or any sample on a navigator that is not `valid()`, is refused: the state and the covariance are held, and `last_status()` is refused until the next aiding reading.

| Argument | Meaning |
| --- | --- |
| `imu` | The sample in the body frame: the angular rate [rad/s] and the specific force [m/s²], as read. |
| `dt` | Time since the previous sample [s]. |

- `as<U>();`: Converts the navigator to scalar type U, with its state.

```cpp
template<typename U>
constexpr INSNavigator<U> as() const;
```

- `update_position(p_meas, lever_body);`: Corrects the state with a position reading, with the design's covariance.

```cpp
constexpr void update_position(const Vec3<T>& p_meas, const Vec3<T>& lever_body = Vec3<T>{});
```

| Argument | Meaning |
| --- | --- |
| `p_meas` | Position of the antenna or the marker, in the navigation frame [m]. |
| `lever_body` | Position of the antenna or the marker from the IMU, in the body frame [m] (default: 0). |

- `update_position(p_meas, gate, lever_body);`: Corrects the state with a position reading unless its NIS passes the gate's threshold, with the design's covariance.

```cpp
constexpr void update_position(const Vec3<T>& p_meas,
                               const design::InnovationGate<T>& gate,
                               const Vec3<T>& lever_body = Vec3<T>{});
```

A reading the gate rejects changes nothing, `last_status()` is `rejected`, and `nis()` gives the NIS that failed.

| Argument | Meaning |
| --- | --- |
| `p_meas` | Position of the antenna or the marker, in the navigation frame [m]. |
| `gate` | The largest NIS taken, a χ² quantile for 3 degrees of freedom: `{.max_nis = 11.34F}` rejects 1 % of good readings. |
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

- `update_position(p_meas, R_pos, gate, lever_body);`: Corrects the state with a position reading that has a covariance of its own, unless its NIS passes the gate's threshold.

```cpp
constexpr void update_position(const Vec3<T>& p_meas,
                               const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
                               const design::InnovationGate<T>& gate,
                               const Vec3<T>& lever_body = Vec3<T>{});
```

| Argument | Meaning |
| --- | --- |
| `p_meas` | Position of the antenna or the marker, in the navigation frame [m]. |
| `R_pos` | Covariance of the reading [m²]. |
| `gate` | The largest NIS taken, a χ² quantile for 3 degrees of freedom. |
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

- `update_velocity(v_meas, R_vel, gate);`: Corrects the state with a velocity reading at the IMU, unless its NIS passes the gate's threshold.

```cpp
constexpr void update_velocity(const Vec3<T>& v_meas,
                               const Matrix<kInsMeasDim, kInsMeasDim, T>& R_vel,
                               const design::InnovationGate<T>& gate);
```

| Argument | Meaning |
| --- | --- |
| `v_meas` | Velocity in the navigation frame [m/s]. |
| `R_vel` | Covariance of the reading [(m/s)²]. |
| `gate` | The largest NIS taken, a χ² quantile for 3 degrees of freedom. |

- `update_zupt(R_zupt);`: Corrects the state with a velocity of zero, while the IMU is known to be at rest.

```cpp
constexpr void update_zupt(const Matrix<kInsMeasDim, kInsMeasDim, T>& R_zupt);
```

| Argument | Meaning |
| --- | --- |
| `R_zupt` | Covariance of the zero velocity [(m/s)²]. |

- `update_zupt(R_zupt, gate);`: Corrects the state with a velocity of zero, unless its NIS passes the gate's threshold.

```cpp
constexpr void update_zupt(const Matrix<kInsMeasDim, kInsMeasDim, T>& R_zupt,
                           const design::InnovationGate<T>& gate);
```

The gate rejects a stop that was declared while the body still moves.

| Argument | Meaning |
| --- | --- |
| `R_zupt` | Covariance of the zero velocity [(m/s)²]. |
| `gate` | The largest NIS taken, a χ² quantile for 3 degrees of freedom. |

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

- `update_heading(psi_meas, R_psi, gate, body_axis);`: Corrects the state with a heading reading, unless its NIS passes the gate's threshold.

```cpp
constexpr void update_heading(T psi_meas,
                              const Matrix<1, 1, T>& R_psi,
                              const design::InnovationGate<T>& gate,
                              const Vec3<T>& body_axis = Vec3<T>{T{1}, T{0}, T{0}});
```

| Argument | Meaning |
| --- | --- |
| `psi_meas` | Heading of the body axis [rad], from north toward east, as `heading()` gives it. |
| `R_psi` | Variance of the reading [rad²], a 1×1 matrix. |
| `gate` | The largest NIS taken, a χ² quantile for 1 degree of freedom: `{.max_nis = 6.63F}` rejects 1 % of good readings. |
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

- `update_orientation(q_meas, R_att, gate);`: Corrects the state with an orientation reading, unless its NIS passes the gate's threshold.

```cpp
constexpr void update_orientation(const Quaternion<T>& q_meas,
                                  const Matrix<3, 3, T>& R_att,
                                  const design::InnovationGate<T>& gate);
```

| Argument | Meaning |
| --- | --- |
| `q_meas` | Orientation, body to navigation frame, normalized here. |
| `R_att` | Covariance of its rotation error in the body frame [rad²]. |
| `gate` | The largest NIS taken, a χ² quantile for 3 degrees of freedom. |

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

- `update_pose(p_meas, q_meas, R_pos, R_att, gate, lever_body);`: Corrects the state with a position, then an orientation, each unless its NIS passes the gate's threshold.

```cpp
constexpr void update_pose(const Vec3<T>& p_meas,
                           const Quaternion<T>& q_meas,
                           const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
                           const Matrix<3, 3, T>& R_att,
                           const design::InnovationGate<T>& gate,
                           const Vec3<T>& lever_body = Vec3<T>{});
```

A position that is refused or rejected stops the update, and the orientation is not used.

| Argument | Meaning |
| --- | --- |
| `p_meas` | Position of the marker, in the navigation frame [m]. |
| `q_meas` | Orientation, body to navigation frame. |
| `R_pos` | Covariance of the position [m²]. |
| `R_att` | Covariance of the orientation's rotation error in the body frame [rad²]. |
| `gate` | The largest NIS taken of each of the two readings, a χ² quantile for 3 degrees of freedom. |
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

- `update_pose_heading(p_meas, psi_meas, R_pos, R_psi, gate_pos, gate_psi, lever_body, body_axis);`: Corrects the state with a position, then a heading, each unless its NIS passes its gate's threshold.

```cpp
constexpr void update_pose_heading(const Vec3<T>& p_meas,
                                   T psi_meas,
                                   const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
                                   const Matrix<1, 1, T>& R_psi,
                                   const design::InnovationGate<T>& gate_pos,
                                   const design::InnovationGate<T>& gate_psi,
                                   const Vec3<T>& lever_body = Vec3<T>{},
                                   const Vec3<T>& body_axis = Vec3<T>{T{1}, T{0}, T{0}});
```

Each reading has a gate of its own, as they differ in size. A position that is refused or rejected stops the update, and the heading is not used.

| Argument | Meaning |
| --- | --- |
| `p_meas` | Position of the antenna, in the navigation frame [m]. |
| `psi_meas` | Heading of the body axis [rad], from north toward east. |
| `R_pos` | Covariance of the position [m²]. |
| `R_psi` | Variance of the heading [rad²], a 1×1 matrix. |
| `gate_pos` | The largest NIS taken of the position, a χ² quantile for 3 degrees of freedom. |
| `gate_psi` | The largest NIS taken of the heading, a χ² quantile for 1 degree of freedom. |
| `lever_body` | Position of the antenna from the IMU, in the body frame [m] (default: 0). |
| `body_axis` | Direction of the antennas' baseline in the body frame (default: +x, forward). |

- `state();`: Returns the state, writable in place. The covariance does not follow a change.

```cpp
constexpr INSState<T>& state();
```

- `filter();`: Returns the error-state filter, writable in place: its `set_process_noise(Q)` replaces the process noise.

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
constexpr bool set_state(const INSState<T>& x);
```

| Argument | Meaning |
| --- | --- |
| `x` | The state. |

Returns: True when it is in force. False, with nothing changed, for an entry that is not finite and for an orientation of norm 0.

- `set_frame(frame);`: Changes the navigation frame. The state is not converted to it.

```cpp
constexpr void set_frame(NavFrame frame);
```

- `reset(x0, P0);`: Restarts the navigator from a state and a covariance, and forgets the last status and the last reading's innovation and NIS.

```cpp
constexpr bool reset(const INSState<T>& x0, const Matrix<kInsErrorDim, kInsErrorDim, T>& P0);
```

The noise, the frame, and the gravity stay.

| Argument | Meaning |
| --- | --- |
| `x0` | The state. |
| `P0` | Covariance of its error: orientation, velocity, position, gyroscope bias, accelerometer bias. |

Returns: True when the navigator restarted. False, with nothing changed, for an x0 that `set_state` refuses, and for a P0 that is not symmetric, positive semidefinite, and finite.

- `valid();`: Returns true when the navigator runs: its design succeeded, or its covariances are positive semidefinite.

```cpp
constexpr bool valid() const;
```

- `last_status();`: Returns whether the last aiding reading was taken (`ok`), refused (`refused`), or rejected by its gate (`rejected`).

```cpp
constexpr UpdateStatus last_status() const;
```

A `predict` that is refused sets `refused` too, until the next aiding reading.

- `innovation();`: Returns the innovation of the last aiding reading taken or rejected, the reading `nis()` is of: 0 before any.

```cpp
constexpr const ColVec<kInsMeasDim, T>& innovation() const;
```

It is the reading less its prediction at the state before the update: 3 entries for a position [m], a velocity [m/s], or an orientation (a rotation in the body frame [rad]), and entry 0 alone for a heading [rad], the other two 0.

- `nis();`: Returns the normalized innovation squared νᵀ·S⁻¹·ν of the last aiding reading taken or rejected, S = H·P·Hᵀ + R: 0 before any.

```cpp
constexpr T nis() const;
```

- `log_likelihood();`: Returns the Gaussian log-likelihood of the last aiding reading taken or rejected, −½(NIS + log det S + n·log 2π) for its n entries: 0 before any.

```cpp
constexpr T log_likelihood() const;
```

## Related functions

- `ins_predict(eskf, x, imu, dt, frame, g);`: Integrates one IMU sample into a state and propagates its error's covariance, for a filter you hold yourself.

```cpp
template<typename T = double>
constexpr void ins_predict(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                           INSState<T>& x,
                           const IMUSample<T>& imu,
                           T dt,
                           NavFrame frame,
                           T g = kStandardGravity<T>);
```

It is `INSNavigator::predict` on an `ErrorStateKalmanFilter` and an `INSState` of your own. An IMU sample or a `dt` that is not finite, or a negative `dt`, changes neither.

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
constexpr Vec3<T> ins_aid_position(const INSState<T>& x, const Vec3<T>& lever_body = Vec3<T>{});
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
                                   INSState<T>& x,
                                   const Vec3<T>& p_meas,
                                   const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
                                   const Vec3<T>& lever_body = Vec3<T>{});
```

It is `INSNavigator::update_position`. It returns nothing: the filter's `last_status()` says whether the reading was taken, and the state is corrected only when it was.

| Argument | Meaning |
| --- | --- |
| `eskf` | The 15-state error filter. |
| `x` | The state, corrected when the reading is taken. |
| `p_meas` | Position of the antenna or the marker, in the navigation frame [m]. |
| `R_pos` | Covariance of the reading [m²]. |
| `lever_body` | Position of the antenna or the marker from the IMU, in the body frame [m] (default: 0). |

- `ins_update_position(eskf, x, p_meas, R_pos, gate, lever_body);`: Corrects a state with a position reading unless its NIS passes the gate's threshold, for a filter you hold yourself.

```cpp
template<typename T = double>
constexpr void ins_update_position(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                                   INSState<T>& x,
                                   const Vec3<T>& p_meas,
                                   const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
                                   const design::InnovationGate<T>& gate,
                                   const Vec3<T>& lever_body = Vec3<T>{});
```

It is `INSNavigator::update_position` with a gate. A reading the gate rejects changes nothing, and the filter's `last_status()` is `rejected`.

| Argument | Meaning |
| --- | --- |
| `eskf` | The 15-state error filter. |
| `x` | The state, corrected when the reading is taken. |
| `p_meas` | Position of the antenna or the marker, in the navigation frame [m]. |
| `R_pos` | Covariance of the reading [m²]. |
| `gate` | The largest NIS taken, a χ² quantile for 3 degrees of freedom, such as `{.max_nis = 11.34F}`. |
| `lever_body` | Position of the antenna or the marker from the IMU, in the body frame [m] (default: 0). |

- `ins_update_velocity(eskf, x, v_meas, R_vel);`: Corrects a state with a velocity reading at the IMU, for a filter you hold yourself.

```cpp
template<typename T = double>
constexpr void ins_update_velocity(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                                   INSState<T>& x,
                                   const Vec3<T>& v_meas,
                                   const Matrix<kInsMeasDim, kInsMeasDim, T>& R_vel);
```

It is `INSNavigator::update_velocity`. A lever arm is not modeled: take its velocity, the angular rate times the arm, off the reading first.

| Argument | Meaning |
| --- | --- |
| `eskf` | The 15-state error filter. |
| `x` | The state, corrected when the reading is taken. |
| `v_meas` | Velocity in the navigation frame [m/s]. |
| `R_vel` | Covariance of the reading [(m/s)²]. |

- `ins_update_velocity(eskf, x, v_meas, R_vel, gate);`: Corrects a state with a velocity reading unless its NIS passes the gate's threshold, for a filter you hold yourself.

```cpp
template<typename T = double>
constexpr void ins_update_velocity(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                                   INSState<T>& x,
                                   const Vec3<T>& v_meas,
                                   const Matrix<kInsMeasDim, kInsMeasDim, T>& R_vel,
                                   const design::InnovationGate<T>& gate);
```

It is `INSNavigator::update_velocity` with a gate.

| Argument | Meaning |
| --- | --- |
| `eskf` | The 15-state error filter. |
| `x` | The state, corrected when the reading is taken. |
| `v_meas` | Velocity in the navigation frame [m/s]. |
| `R_vel` | Covariance of the reading [(m/s)²]. |
| `gate` | The largest NIS taken, a χ² quantile for 3 degrees of freedom. |

- `ins_update_zupt(eskf, x, R_zupt);`: Corrects a state with a velocity of zero while the IMU is known to be at rest (ZUPT), for a filter you hold yourself.

```cpp
template<typename T = double>
constexpr void ins_update_zupt(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                               INSState<T>& x,
                               const Matrix<kInsMeasDim, kInsMeasDim, T>& R_zupt);
```

It is `INSNavigator::update_zupt`.

| Argument | Meaning |
| --- | --- |
| `eskf` | The 15-state error filter. |
| `x` | The state, corrected when the reading is taken. |
| `R_zupt` | Covariance of the zero velocity [(m/s)²]. |

- `ins_update_zupt(eskf, x, R_zupt, gate);`: Corrects a state with a velocity of zero unless its NIS passes the gate's threshold, for a filter you hold yourself.

```cpp
template<typename T = double>
constexpr void ins_update_zupt(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                               INSState<T>& x,
                               const Matrix<kInsMeasDim, kInsMeasDim, T>& R_zupt,
                               const design::InnovationGate<T>& gate);
```

It is `INSNavigator::update_zupt` with a gate, which rejects a stop declared while the body still moves.

| Argument | Meaning |
| --- | --- |
| `eskf` | The 15-state error filter. |
| `x` | The state, corrected when the reading is taken. |
| `R_zupt` | Covariance of the zero velocity [(m/s)²]. |
| `gate` | The largest NIS taken, a χ² quantile for 3 degrees of freedom. |

- `ins_update_heading(eskf, x, psi_meas, R_psi, frame, body_axis);`: Corrects a state with a heading reading, such as a dual-antenna baseline's or a compass's, for a filter you hold yourself.

```cpp
template<typename T = double>
constexpr void ins_update_heading(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                                  INSState<T>& x,
                                  T psi_meas,
                                  const Matrix<1, 1, T>& R_psi,
                                  NavFrame frame,
                                  const Vec3<T>& body_axis = Vec3<T>{T{1}, T{0}, T{0}});
```

It is `INSNavigator::update_heading`. The innovation, the reading less the heading of `body_axis` in the state, is wrapped to half a turn either way. A heading that is not finite is refused, as every reading is (`last_status()`).

| Argument | Meaning |
| --- | --- |
| `eskf` | The 15-state error filter. |
| `x` | The state, corrected when the reading is taken. |
| `psi_meas` | Heading of the body axis [rad], from north toward east, as `heading()` gives it. |
| `R_psi` | Variance of the reading [rad²], a 1×1 matrix. |
| `frame` | Navigation frame, NED or ENU. |
| `body_axis` | Direction of the antennas' baseline in the body frame, of any length (default: +x, forward). |

- `ins_update_heading(eskf, x, psi_meas, R_psi, gate, frame, body_axis);`: Corrects a state with a heading reading unless its NIS passes the gate's threshold, for a filter you hold yourself.

```cpp
template<typename T = double>
constexpr void ins_update_heading(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                                  INSState<T>& x,
                                  T psi_meas,
                                  const Matrix<1, 1, T>& R_psi,
                                  const design::InnovationGate<T>& gate,
                                  NavFrame frame,
                                  const Vec3<T>& body_axis = Vec3<T>{T{1}, T{0}, T{0}});
```

It is `INSNavigator::update_heading` with a gate.

| Argument | Meaning |
| --- | --- |
| `eskf` | The 15-state error filter. |
| `x` | The state, corrected when the reading is taken. |
| `psi_meas` | Heading of the body axis [rad], from north toward east, as `heading()` gives it. |
| `R_psi` | Variance of the reading [rad²], a 1×1 matrix. |
| `gate` | The largest NIS taken, a χ² quantile for 1 degree of freedom, such as `{.max_nis = 6.63F}`. |
| `frame` | Navigation frame, NED or ENU. |
| `body_axis` | Direction of the antennas' baseline in the body frame, of any length (default: +x, forward). |

- `ins_update_orientation(eskf, x, q_meas, R_att);`: Corrects a state with an orientation reading, such as a motion-capture system's, for a filter you hold yourself.

```cpp
template<typename T = double>
constexpr void ins_update_orientation(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                                      INSState<T>& x,
                                      const Quaternion<T>& q_meas,
                                      const Matrix<3, 3, T>& R_att);
```

It is `INSNavigator::update_orientation`. The innovation is the rotation from the state's orientation to the reading, in the body frame, $\delta\theta = \log(q^{-1} \otimes q_{\mathrm{meas}})$. A reading that is not finite, or a quaternion of zeros, which is no orientation, is refused (`last_status()`).

| Argument | Meaning |
| --- | --- |
| `eskf` | The 15-state error filter. |
| `x` | The state, corrected when the reading is taken. |
| `q_meas` | Orientation, body to navigation frame, normalized here. |
| `R_att` | Covariance of its rotation error in the body frame [rad²]. |

- `ins_update_orientation(eskf, x, q_meas, R_att, gate);`: Corrects a state with an orientation reading unless its NIS passes the gate's threshold, for a filter you hold yourself.

```cpp
template<typename T = double>
constexpr void ins_update_orientation(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                                      INSState<T>& x,
                                      const Quaternion<T>& q_meas,
                                      const Matrix<3, 3, T>& R_att,
                                      const design::InnovationGate<T>& gate);
```

It is `INSNavigator::update_orientation` with a gate.

| Argument | Meaning |
| --- | --- |
| `eskf` | The 15-state error filter. |
| `x` | The state, corrected when the reading is taken. |
| `q_meas` | Orientation, body to navigation frame, normalized here. |
| `R_att` | Covariance of its rotation error in the body frame [rad²]. |
| `gate` | The largest NIS taken, a χ² quantile for 3 degrees of freedom. |

- `ins_update_pose(eskf, x, p_meas, q_meas, R_pos, R_att, lever_body);`: Corrects a state with a position, then an orientation, such as a camera's pose, for a filter you hold yourself.

```cpp
template<typename T = double>
constexpr void ins_update_pose(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                               INSState<T>& x,
                               const Vec3<T>& p_meas,
                               const Quaternion<T>& q_meas,
                               const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
                               const Matrix<3, 3, T>& R_att,
                               const Vec3<T>& lever_body = Vec3<T>{});
```

It is `INSNavigator::update_pose`. The lever arm applies to the position. A refused position stops the update, and the orientation is not used.

| Argument | Meaning |
| --- | --- |
| `eskf` | The 15-state error filter. |
| `x` | The state, corrected by each reading taken. |
| `p_meas` | Position of the marker, in the navigation frame [m]. |
| `q_meas` | Orientation, body to navigation frame. |
| `R_pos` | Covariance of the position [m²]. |
| `R_att` | Covariance of the orientation's rotation error in the body frame [rad²]. |
| `lever_body` | Position of the marker from the IMU, in the body frame [m] (default: 0). |

- `ins_update_pose(eskf, x, p_meas, q_meas, R_pos, R_att, gate, lever_body);`: Corrects a state with a position, then an orientation, each unless its NIS passes the gate's threshold, for a filter you hold yourself.

```cpp
template<typename T = double>
constexpr void ins_update_pose(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                               INSState<T>& x,
                               const Vec3<T>& p_meas,
                               const Quaternion<T>& q_meas,
                               const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
                               const Matrix<3, 3, T>& R_att,
                               const design::InnovationGate<T>& gate,
                               const Vec3<T>& lever_body = Vec3<T>{});
```

It is `INSNavigator::update_pose` with a gate. A position that is refused or rejected stops the update, and the orientation is not used.

| Argument | Meaning |
| --- | --- |
| `eskf` | The 15-state error filter. |
| `x` | The state, corrected by each reading taken. |
| `p_meas` | Position of the marker, in the navigation frame [m]. |
| `q_meas` | Orientation, body to navigation frame. |
| `R_pos` | Covariance of the position [m²]. |
| `R_att` | Covariance of the orientation's rotation error in the body frame [rad²]. |
| `gate` | The largest NIS taken of each of the two readings, a χ² quantile for 3 degrees of freedom. |
| `lever_body` | Position of the marker from the IMU, in the body frame [m] (default: 0). |

- `ins_update_pose_heading(eskf, x, p_meas, psi_meas, R_pos, R_psi, frame, lever_body, body_axis);`: Corrects a state with a position, then a heading, such as a dual-antenna GNSS receiver's, for a filter you hold yourself.

```cpp
template<typename T = double>
constexpr void ins_update_pose_heading(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                                       INSState<T>& x,
                                       const Vec3<T>& p_meas,
                                       T psi_meas,
                                       const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
                                       const Matrix<1, 1, T>& R_psi,
                                       NavFrame frame,
                                       const Vec3<T>& lever_body = Vec3<T>{},
                                       const Vec3<T>& body_axis = Vec3<T>{T{1}, T{0}, T{0}});
```

It is `INSNavigator::update_pose_heading`. A refused position stops the update, and the heading is not used.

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

- `ins_update_pose_heading(eskf, x, p_meas, psi_meas, R_pos, R_psi, gate_pos, gate_psi, frame, lever_body, body_axis);`: Corrects a state with a position, then a heading, each unless its NIS passes its gate's threshold, for a filter you hold yourself.

```cpp
template<typename T = double>
constexpr void ins_update_pose_heading(ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
                                       INSState<T>& x,
                                       const Vec3<T>& p_meas,
                                       T psi_meas,
                                       const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
                                       const Matrix<1, 1, T>& R_psi,
                                       const design::InnovationGate<T>& gate_pos,
                                       const design::InnovationGate<T>& gate_psi,
                                       NavFrame frame,
                                       const Vec3<T>& lever_body = Vec3<T>{},
                                       const Vec3<T>& body_axis = Vec3<T>{T{1}, T{0}, T{0}});
```

It is `INSNavigator::update_pose_heading` with a gate for each reading, as they differ in size. A position that is refused or rejected stops the update, and the heading is not used.

| Argument | Meaning |
| --- | --- |
| `eskf` | The 15-state error filter. |
| `x` | The state, corrected by each reading taken. |
| `p_meas` | Position of the antenna, in the navigation frame [m]. |
| `psi_meas` | Heading of the body axis [rad], from north toward east. |
| `R_pos` | Covariance of the position [m²]. |
| `R_psi` | Variance of the heading [rad²], a 1×1 matrix. |
| `gate_pos` | The largest NIS taken of the position, a χ² quantile for 3 degrees of freedom. |
| `gate_psi` | The largest NIS taken of the heading, a χ² quantile for 1 degree of freedom. |
| `frame` | Navigation frame, NED or ENU. |
| `lever_body` | Position of the antenna from the IMU, in the body frame [m] (default: 0). |
| `body_axis` | Direction of the antennas' baseline in the body frame (default: +x, forward). |

## Constants

| Constant | Meaning |
| --- | --- |
| `kInsErrorDim` | Error-state dimension for full navigation ESKF (attitude, v, p, gyro bias, accel bias). |
| `kInsMeasDim` | Sparse aiding measurement size (position or velocity triad). |
| `ins_err::dtheta` | attitude error δθ [rad] (3). |
| `ins_err::dv` | velocity error δv [m/s] (3). |
| `ins_err::dp` | position error δp [m] (3). |
| `ins_err::dbg` | gyro bias error δb_g [rad/s] (3). |
| `ins_err::dba` | accel bias error δb_a [m/s²] (3). |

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
