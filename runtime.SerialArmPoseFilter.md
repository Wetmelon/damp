# SerialArmPoseFilter

Runs an arm's pose filter: joint values from the relative gyro rates of the links, corrected by the readings the arm has.

Header <damp/kinematics/serial_arm_pose.hpp>, Category Robot kinematics

## Description

Each tick, step(imus, dt) or predict(imus, dt), which is the same without the return:

1. With a `LinkAttitude`, the attitude ESKF of its frame takes that link's gyro and, unless the gate skips it, its accelerometer.

2. Each revolute joint's rate is its two links' relative rate about its axis. The axis is z in the parent's frame and, whatever q is, (0, sin α, cos α) in the child's, so

$$
\dot q_j = \sin\alpha_j\,\omega^{y}_{j+1} + \cos\alpha_j\,\omega^{z}_{j+1} - \omega^{z}_{j},
$$

with the gyros as they read: a z bias the two share cancels where their axes are parallel (α = 0). A prismatic joint's rate is 0, since no gyro sees a stroke.

3. q integrates the rates, wrapped or clamped into the joints' limits, and P grows by Q_c dt.

4. With a `LinkLevels`, each link's accelerometer is compared with what it would read on an arm at q̂ that moves as the gyros say. With a the one and f the other, both turned into the world, the link is off by the small rotation a × f/g², but for a turn around the vertical, which a level does not show. The difference of two links along the axis n of the joint between them corrects that joint,

$$
n \cdot \frac{a_{j+1} \times f_{j+1} - a_j \times f_j}{g^2}
        = \big(1 - (n \cdot \hat g)^2\big)\,\delta q_j + v ,
$$

which fades out by itself as the axis comes near the vertical. The cross product and not an angle: f differentiates the gyros and is noisy, and the average of an angle of noisy vectors is off, while the product is linear in each. The motion in f comes from the gyros alone and never from q̂'s own changes, which hold the corrections.

The gyros alone drift, so the pose needs absolute readings: a `LinkLevels`, or, as often as they come, `update_joint` (an encoder, a length sensor), `update_position`, and `update_height`. Each is a Joseph-form Kalman update. The attitude's uncertainty is not in P: a position reading corrects the joints and takes the attitude as known.

`nis()` reads the normalized innovation squared of the last reading, and `log_likelihood()` its Gaussian log-likelihood. An update given an `InnovationGate` last, `filt.update_joint(0, y, {.max_nis = 6.63F})`, rejects a reading whose NIS passes the threshold: the joints and P stay, and `last_status()` is rejected. A position is taken or rejected whole, on the NIS of all its components. An attitude that is off by more than the position's noise shows in that NIS, since P does not hold it.

Its surface is the other estimators': `valid()` is false for a failed design (which does not compile where the filter is constant-evaluated), a default-constructed filter, or one built with joints that are not finite, and an invalid filter changes nothing. `set_state`(q), reset(q0), and reset(q0, P0) return false, with nothing changed, for joints that are not finite or a covariance that is not one (the attitude filter's too). `last_status()` is what the last predict or update did: refused, with the joints, P, and the attitude as they were, for a gyro, a dt, or a reading that is not finite, a reading whose noise neither the design nor the call gives, or a gate whose threshold is not finite and positive. An accelerometer that is not finite is refused alone: the gyros still carry the tick.

```cpp
const auto& q = filt.step(imus, dt);   // one IMUSample per DH frame, base first
filt.update_joint(0, swing_encoder);
const auto bucket = filt.tip();        // in the world
```

## Designs

| Design | What it does |
| --- | --- |
| `serial_arm_pose` | Designs a filter that estimates an arm's joints from an inertial sensor on each link, for a machine without joint encoders, such as an excavator. |

## Construction

- `SerialArmPoseFilter();`: Constructs a filter with no design, which is not `valid()` until it is assigned one.

```cpp
constexpr SerialArmPoseFilter();
```

- `SerialArmPoseFilter(result, q0);`: Constructs the filter from its design, in any scalar.

```cpp
template<typename U>
constexpr SerialArmPoseFilter(const design::SerialArmPoseResult<N, U, kParts>& result,
                              const Joints& q0 = {});
```

Non-explicit so design-is-deploy copy-init works. A failed design does not compile where the filter is constant-evaluated; at run time the filter is not `valid()`.

| Argument | Meaning |
| --- | --- |
| `result` | `design::serial_arm_pose`. |
| `q0` | Initial joint values. |

- `SerialArmPoseFilter(other);`: Constructs the same filter in another scalar, with its state and last status.

```cpp
template<typename U>
constexpr SerialArmPoseFilter(const SerialArmPoseFilter<N, U, kParts>& other);
```

## Object functions

- `predict(imus, dt);`: Runs one period of the IMUs: the attitude filter's tick, the joints' rates integrated over dt, and the links' levels.

```cpp
constexpr void predict(const Imus& imus, T dt);
```

| Argument | Meaning |
| --- | --- |
| `imus` | One sample per DH frame, base first, each in its IMU's own axes. |
| `dt` | Time since the last tick [s]; one that is not finite or is negative is refused (`last_status()`). |

- `step(imus, dt);`: Runs one tick, predict(imus, dt), and returns the joint estimate q̂.

```cpp
constexpr const Joints& step(const Imus& imus, T dt);
```

- `as<U>();`: Converts the filter to scalar type U, with its state.

```cpp
template<typename U>
constexpr SerialArmPoseFilter<N, U, kParts> as() const;
```

- `valid();`: Returns true when the filter was built from a successful design, its start is finite, and its attitude filter, where the design has one, is `valid()`.

```cpp
constexpr bool valid() const;
```

- `last_status();`: Returns what the last predict or update did: taken, refused (a reading that is not finite or has no noise, or a filter that is not `valid()`), or rejected by its gate.

```cpp
constexpr UpdateStatus last_status() const;
```

- `nis();`: Returns the normalized innovation squared νᵀ·S⁻¹·ν of the last joint or position reading taken or rejected: 0 before any.

```cpp
constexpr T nis() const;
```

A position's is the sum over its components, each against the estimate the one before left, which is the whole reading's νᵀ·S⁻¹·ν where the arm is linear over the correction.

- `log_likelihood();`: Returns the Gaussian log-likelihood of the last joint or position reading taken or rejected, −½(NIS + log det S + n·log 2π) for its n components: 0 before any.

```cpp
constexpr T log_likelihood() const;
```

- `arm();`: Returns the arm.

```cpp
constexpr const SerialArm<N, T>& arm() const;
```

- `state();`: Returns the joint estimate q̂.

```cpp
constexpr const Joints& state() const;
```

- `joint_rates();`: Returns the last tick's joint rates, 0 on a prismatic joint.

```cpp
constexpr const Joints& joint_rates() const;
```

- `covariance();`: Returns the joint covariance P.

```cpp
constexpr const Covariance& covariance() const;
```

- `mounts();`: Returns each IMU's orientation in its link's DH frame.

```cpp
constexpr const Mounts& mounts() const;
```

- `attitude_frame();`: Returns the index of the DH frame that carries the attitude.

```cpp
constexpr size_t attitude_frame() const;
```

- `attitude();`: Returns the attitude filter, to seed its orientation and bias.

```cpp
constexpr ESKFOrientationFilter<T, 3>& attitude();
```

- `frames_world();`: Returns the world poses of the DH frames {0,…,N}.

```cpp
constexpr Frames frames_world() const;
```

The chain's origin is the world's. Without an attitude its base is the world's axes; with one on frame k, the base is turned by $R_{\mathrm{att}}\,(R^{0}_{k})^{\top}$, so that frame k has the attitude filter's orientation.

- `tip();`: Returns the world pose of the last frame, the tool.

```cpp
constexpr Pose<T> tip() const;
```

- `set_state(q);`: Overwrites the joint estimate, held to the limits, and keeps P.

```cpp
constexpr bool set_state(const Joints& q);
```

| Argument | Meaning |
| --- | --- |
| `q` | Joint values. |

Returns: True when it is in force. False, with nothing changed, for a value that is not finite.

- `set_mounts(mounts);`: Sets the IMUs' orientations: false, with nothing changed, for one that is not finite.

```cpp
constexpr bool set_mounts(const Mounts& mounts);
```

- `reset();`: Returns the filter to its start: the joints it was built with, the design's covariance, and the attitude at the identity with no bias. The noise and the mounts stay.

```cpp
constexpr void reset();
```

- `reset(q0);`: Restarts from joint values, with the covariance `reset()` returns to, and the attitude at the identity with no bias.

```cpp
constexpr bool reset(const Joints& q0);
```

What is forgotten and what is kept are as in `reset(q0, P0)`.

| Argument | Meaning |
| --- | --- |
| `q0` | Joint values. |

Returns: True when the filter restarted. False, with nothing changed, for a value that is not finite.

- `reset(q0, P0);`: Restarts from joint values and their covariance, the rates zeroed and the last status forgotten.

```cpp
constexpr bool reset(const Joints& q0, const Covariance& P0);
```

The noise and the mounts stay, and so does the start that `reset()` returns to. A filter that was not `valid()` for the joints it was built with is valid after it.

| Argument | Meaning |
| --- | --- |
| `q0` | Joint values. |
| `P0` | Joint covariance, positive semidefinite; it may be singular. |

Returns: True when the filter restarted. False, with nothing changed, for a joint value that is not finite, and for a P0 that is not symmetric, positive semidefinite, and finite.

- `reset(q0, P0, P0_att);`: Restarts the joints as without an attitude, and the attitude filter from the identity and no bias.

```cpp
constexpr bool reset(const Joints& q0, const Covariance& P0, const Matrix<6, 6, T>& P0_att);
```

| Argument | Meaning |
| --- | --- |
| `q0` | Joint values. |
| `P0` | Joint covariance. |
| `P0_att` | The attitude filter's error covariance. |

Returns: True when the filter restarted. False, with nothing changed, for a joint value that is not finite, and for a P0 or a P0_att that is not symmetric, positive semidefinite, and finite.

- `update_joint(j, y, R_var);`: Corrects with a joint's own reading: an encoder's angle or a length sensor's stroke.

```cpp
constexpr void update_joint(size_t j, T y, const damp::optional<T>& R_var = damp::nullopt);
```

A revolute joint whose range is exactly one turn (`DHJoint`'s default) is `continuous()`: its innovation wraps to [−π, π) and its estimate into its range. Every other joint, a multi-turn one included, takes the plain difference and is held to its limits.

| Argument | Meaning |
| --- | --- |
| `j` | Joint index, below N. |
| `y` | The reading, in the joint's coordinate. |
| `R_var` | Its variance (the default: the design's angle_std² or length_std²; refused without either). |

- `update_joint(j, y, gate);`: Corrects with a joint's own reading unless its NIS passes the gate's threshold, with the design's variance.

```cpp
constexpr void update_joint(size_t j, T y, const design::InnovationGate<T>& gate);
```

| Argument | Meaning |
| --- | --- |
| `j` | Joint index, below N. |
| `y` | The reading, in the joint's coordinate. |
| `gate` | The largest NIS taken, a χ² quantile for 1 degree of freedom: `{.max_nis = 6.63F}` rejects 1 % of good readings. |

- `update_joint(j, y, R_var, gate);`: Corrects with a joint's own reading that has a variance of its own, unless its NIS passes the gate's threshold.

```cpp
constexpr void update_joint(size_t j,
                            T y,
                            const damp::optional<T>& R_var,
                            const design::InnovationGate<T>& gate);
```

| Argument | Meaning |
| --- | --- |
| `j` | Joint index, below N. |
| `y` | The reading, in the joint's coordinate. |
| `R_var` | Its variance (`nullopt`: the design's). |
| `gate` | The largest NIS taken, a χ² quantile for 1 degree of freedom. |

- `update_position(frame, p, axes, R_var);`: Corrects with the world position of a DH frame's origin: a marker, GPS, or a laser plane.

```cpp
constexpr void update_position(size_t frame,
                               const Vec3<T>& p,
                               PositionAxes axes = PositionAxes::all(),
                               const damp::optional<T>& R_var = damp::nullopt);
```

The selected components are fused one after the other, each a scalar update linearized at the estimate the one before left, with the same variance and independent noise. With the attitude on frame k the base turns with the joints below k, so joint j's column of the Jacobian is, in the world with its origin at the chain's,

$$
\frac{\partial p_f}{\partial q_j} =
   \begin{cases}
     [j < f]\, z_j \times (p_f - p_j) - [j < k]\, z_j \times p_f & \text{revolute} \\
     [j < f]\, z_j & \text{prismatic.}
   \end{cases}
$$

| Argument | Meaning |
| --- | --- |
| `frame` | DH frame, 0 to N (N: the tool). |
| `p` | Its measured world position; a component `axes` leaves out is not read. |
| `axes` | Which components the reading gives. |
| `R_var` | Variance per component (the default: the design's position_std²; refused without either). |

- `update_position(frame, p, gate);`: Corrects with the world position of a DH frame's origin unless its NIS passes the gate's threshold, with the design's variance.

```cpp
constexpr void update_position(size_t frame,
                               const Vec3<T>& p,
                               const design::InnovationGate<T>& gate);
```

| Argument | Meaning |
| --- | --- |
| `frame` | DH frame, 0 to N (N: the tool). |
| `p` | Its measured world position. |
| `gate` | The largest NIS taken, a χ² quantile for 3 degrees of freedom: `{.max_nis = 11.34F}` rejects 1 % of good readings. |

- `update_position(frame, p, axes, gate);`: Corrects with some components of a DH frame's position unless their NIS passes the gate's threshold.

```cpp
constexpr void update_position(size_t frame,
                               const Vec3<T>& p,
                               PositionAxes axes,
                               const design::InnovationGate<T>& gate);
```

The reading is taken or rejected whole: a component that is off takes the others with it.

| Argument | Meaning |
| --- | --- |
| `frame` | DH frame, 0 to N (N: the tool). |
| `p` | Its measured world position; a component `axes` leaves out is not read. |
| `axes` | Which components the reading gives. |
| `gate` | The largest NIS taken, a χ² quantile for as many degrees of freedom as `axes` gives components: 6.63, 9.21, and 11.34 reject 1 % of good readings of 1, 2, and 3. |

- `update_position(frame, p, axes, R_var, gate);`: Corrects with some components of a DH frame's position, with a variance of their own, unless their NIS passes the gate's threshold.

```cpp
constexpr void update_position(size_t frame,
                               const Vec3<T>& p,
                               PositionAxes axes,
                               const damp::optional<T>& R_var,
                               const design::InnovationGate<T>& gate);
```

| Argument | Meaning |
| --- | --- |
| `frame` | DH frame, 0 to N (N: the tool). |
| `p` | Its measured world position; a component `axes` leaves out is not read. |
| `axes` | Which components the reading gives. |
| `R_var` | Variance per component (`nullopt`: the design's). |
| `gate` | The largest NIS taken, a χ² quantile for as many degrees of freedom as `axes` gives components. |

- `update_height(frame, z, R_var);`: Corrects with the world height of a DH frame's origin: `update_position` with `PositionAxes::z_only()`.

```cpp
constexpr void update_height(size_t frame, T z, const damp::optional<T>& R_var = damp::nullopt);
```

- `update_height(frame, z, gate);`: Corrects with the world height of a DH frame's origin unless its NIS passes the gate's threshold, a χ² quantile for 1 degree of freedom.

```cpp
constexpr void update_height(size_t frame, T z, const design::InnovationGate<T>& gate);
```

- `update_height(frame, z, R_var, gate);`: Corrects with the world height of a DH frame's origin, with a variance of its own, unless its NIS passes the gate's threshold.

```cpp
constexpr void update_height(size_t frame,
                             T z,
                             const damp::optional<T>& R_var,
                             const design::InnovationGate<T>& gate);
```

## Related functions

The functions of its header are on Arm readings and simulated IMUs.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `N` | Number of joints. |
| `T` | Scalar type (default float for embedded). |
| `kParts` | The options its design was given, deduced from it: without a `LinkAttitude` or the others the filter holds nothing for it and runs nothing of it. |

## See also

- `design::serial_arm_pose`
