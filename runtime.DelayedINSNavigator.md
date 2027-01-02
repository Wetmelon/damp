# DelayedINSNavigator

Runs an `INSNavigator` whose aiding readings may arrive late, such as a GNSS fix, each applied at the time it was taken.

Header <damp/estimation/delayed_ins.hpp>, Category Attitude and navigation

## Description

A GNSS fix arrives 50 to 200 ms after its epoch, and at 30 m/s the vehicle has moved up to 6 m since. Give the navigator to a `DelayedINSNavigator` with how far back a reading may reach, then tick it in the navigator's place: `predict(imu, dt)` at every IMU sample, and the update of each reading when it arrives, with its age in seconds. `state()` is the state now, at the IMU's rate.

```cpp
constexpr auto kDesign = design::ins_eskf({.gyro_density = 1e-3, .accel_density = 1e-2,
                                           .gyro_bias_walk = 1e-4, .accel_bias_walk = 1e-3,
                                           .position_std = 0.5});
// 10 steps of 20 ms: fixes up to 200 ms old
static constinit DelayedINSNavigator nav{INSNavigator{kDesign.as<float>()}, Lookback<10>{}, 0.02F};

void on_imu(const IMUSample<float>& imu, float dt) {
    nav.predict(imu, dt);
    const INSState<float>& x = nav.state(); // now, not 200 ms ago
}

void on_fix(const Vec3<float>& p_ned, const Vec3<float>& v_ned, float age) { // from its time stamp: now less its epoch [s]
    nav.update_position(p_ned, age);
    nav.update_velocity(v_ned, 0.01F * Matrix<3, 3, float>::identity(), age);
}
```

#### Lookback

The IMU's samples are gathered into steps of the length given at construction, each closed at the sample nearest to it, and the navigator runs N steps behind. A reading may be as old as N steps, and `reach()` is the most now: 0 at the start and after a reset, then N to N + 1 steps. Take N times the step above the longest latency. A step of 10 to 20 ms suits most vehicles: a longer one costs fewer ticks of the filter, and a coarser rate and specific force where a reading's epoch falls inside it.

#### Epoch

A reading's age is the time since its epoch, up to the last IMU sample [s]: 0 is a reading taken with that sample. With a receiver's pulse per second (PPS), latch a timer on the pulse, and the age is the timer now less the epoch on it. The epoch may fall anywhere between two IMU samples. An age that is negative or past `reach()` is refused.

#### When a reading takes effect

A reading is held until the navigator reaches its epoch, N steps after it was taken, whenever it arrived. Until then `state()` runs on the IMU without it. This is the price of a tick with no burst: a fix that corrects the state 200 ms after its epoch in place of 100 ms leaves the IMU 100 ms longer on its own, over which it drifts little.

#### Gates and refusals

`last_status()` says at once whether a reading is held: `refused` for one that is not finite, a covariance or a gate that is not one, an age out of reach, or no place left. The gate is judged when the navigator reaches the epoch, as on `INSNavigator`: `readings_rejected()` counts those it did not take, and `navigator()` has the NIS and the innovation of the last.

#### Pose and zero velocity

A pose is its position and its orientation or heading: two updates with the same age. A zero-velocity update is `update_velocity(Vec3<float>{}, R, 0.0F)`.

#### Cost

The filter runs once a step, not once a sample, and no tick runs the lookback's filter steps again. A sample within a step takes two mechanizations and no covariance. The longest tick ends a step: one filter predict, one more for each epoch inside the step, the step's readings, and N steps' motion composed. None of it grows with the IMU's rate. On a desktop CPU in float with 5 steps, a sample takes a fifth of `INSNavigator::predict`, the end of a step 2.3 times it, and one that takes a position and a velocity 11 times, where `INSNavigator` takes 8 for the two and its predict. To run a second navigator again over 100 ms at 1 kHz would take 100 predicts in one tick.

The RAM is the navigator's, 68 bytes in float for each of N + 1 steps, and some 80 for each reading held: 3.1 kB with 5 steps and 8 readings, where `INSNavigator` alone takes 2.0 kB.

## Construction

- `DelayedINSNavigator(nav, Lookback<N>, step, HeldReadings<R>);`: Takes a navigator at its start, how many steps back a reading may reach, and a step's length.

```cpp
constexpr DelayedINSNavigator(const INSNavigator<T>& nav,
                              Lookback<N>,
                              T step,
                              HeldReadings<R> = {});
```

A length that is not finite and positive does not compile when constant-evaluated. At run time the navigator is not `valid()`.

| Argument | Meaning |
| --- | --- |
| `nav` | The navigator, which is copied, with its frame, its gravity, and its state. |
| `lookback` | `Lookback<N>{}`: the steps between the navigator and the present. |
| `step` | Length of a step [s]: N times it is the oldest reading taken. |
| `readings` | `HeldReadings<R>{}`: the readings held at once (default: 8). |

## Object functions

| Member | What it is |
| --- | --- |
| `state()``heading()` | The state now, and the heading of a body axis. |
| `last_status()` | Whether the last reading is held. |
| `navigator()` | The `INSNavigator`, `reach()` behind the present: its covariance, NIS, and innovation. |
| `reach()``readings_held()``readings_rejected()` | The oldest age a reading may have, those waiting, and those not taken. |

- `state();`: Returns the state now, at the last IMU sample: orientation, velocity, position, and the two biases.

```cpp
constexpr const INSState<T>& state() const;
```

- `heading(body_axis);`: Returns the horizontal heading of a body axis now [rad], from north toward east.

```cpp
constexpr T heading(const Vec3<T>& body_axis = Vec3<T>{T{1}, T{0}, T{0}}) const;
```

| Argument | Meaning |
| --- | --- |
| `body_axis` | Direction in the body frame, of any length (default: +x, forward). |

- `last_status();`: Returns whether the last reading is held (`ok`) or was refused (`refused`: unusable, out of reach, or no place left). A `predict` that is refused sets `refused` too.

```cpp
constexpr UpdateStatus last_status() const;
```

- `navigator();`: Returns the navigator, `reach()` behind the present: its state and covariance then, and what became of the last reading it came to.

```cpp
constexpr const INSNavigator<T>& navigator() const;
```

- `reach();`: Returns the oldest age a reading may have now [s]: how far the navigator is behind the present.

```cpp
constexpr T reach() const;
```

- `readings_held();`: Returns how many readings wait for the navigator to reach them.

```cpp
constexpr size_t readings_held() const;
```

- `readings_rejected();`: Returns how many readings the navigator has reached and not taken since the start or a reset, most of them past their gate.

```cpp
constexpr size_t readings_rejected() const;
```

- `predict(imu, dt);`: Integrates one IMU sample into the state now, and at the end of a step carries the navigator over the oldest one, with the readings taken in it.

```cpp
constexpr void predict(const IMUSample<T>& imu, T dt);
```

A sample that is not finite, a `dt` that is negative or not finite, or any sample on a navigator that is not `valid()`, is refused as by `INSNavigator`: the state is held, and its time counts in no reading's age.

| Argument | Meaning |
| --- | --- |
| `imu` | The sample in the body frame: the angular rate [rad/s] and the specific force [m/s²], as read. |
| `dt` | Time since the previous sample [s]. |

- `update_position(p_meas, age, lever_body);`: Corrects the state with a position reading, with the design's covariance.

```cpp
constexpr void update_position(const Vec3<T>& p_meas, T age, const Vec3<T>& lever_body = Vec3<T>{});
```

| Argument | Meaning |
| --- | --- |
| `p_meas` | Position of the antenna or the marker, in the navigation frame [m]. |
| `age` | Time since the reading was taken, up to the last IMU sample [s]. |
| `lever_body` | Position of the antenna or the marker from the IMU, in the body frame [m] (default: 0). |

- `update_position(p_meas, age, gate, lever_body);`: Corrects the state with a position reading unless its NIS passes the gate's threshold, with the design's covariance.

```cpp
constexpr void update_position(const Vec3<T>& p_meas,
                               T age,
                               const design::InnovationGate<T>& gate,
                               const Vec3<T>& lever_body = Vec3<T>{});
```

| Argument | Meaning |
| --- | --- |
| `p_meas` | Position of the antenna or the marker, in the navigation frame [m]. |
| `age` | Time since the reading was taken, up to the last IMU sample [s]. |
| `gate` | The largest NIS taken, a χ² quantile for 3 degrees of freedom. |
| `lever_body` | Position of the antenna or the marker from the IMU, in the body frame [m] (default: 0). |

- `update_position(p_meas, R_pos, age, lever_body);`: Corrects the state with a position reading that has a covariance of its own.

```cpp
constexpr void update_position(const Vec3<T>& p_meas,
                               const Covariance& R_pos,
                               T age,
                               const Vec3<T>& lever_body = Vec3<T>{});
```

| Argument | Meaning |
| --- | --- |
| `p_meas` | Position of the antenna or the marker, in the navigation frame [m]. |
| `R_pos` | Covariance of the reading [m²]. |
| `age` | Time since the reading was taken, up to the last IMU sample [s]. |
| `lever_body` | Position of the antenna or the marker from the IMU, in the body frame [m] (default: 0). |

- `update_position(p_meas, R_pos, age, gate, lever_body);`: Corrects the state with a position reading that has a covariance of its own, unless its NIS passes the gate's threshold.

```cpp
constexpr void update_position(const Vec3<T>& p_meas,
                               const Covariance& R_pos,
                               T age,
                               const design::InnovationGate<T>& gate,
                               const Vec3<T>& lever_body = Vec3<T>{});
```

| Argument | Meaning |
| --- | --- |
| `p_meas` | Position of the antenna or the marker, in the navigation frame [m]. |
| `R_pos` | Covariance of the reading [m²]. |
| `age` | Time since the reading was taken, up to the last IMU sample [s]. |
| `gate` | The largest NIS taken, a χ² quantile for 3 degrees of freedom. |
| `lever_body` | Position of the antenna or the marker from the IMU, in the body frame [m] (default: 0). |

- `update_velocity(v_meas, R_vel, age);`: Corrects the state with a velocity reading at the IMU, or a velocity of zero while it is known to be at rest.

```cpp
constexpr void update_velocity(const Vec3<T>& v_meas, const Covariance& R_vel, T age);
```

| Argument | Meaning |
| --- | --- |
| `v_meas` | Velocity in the navigation frame [m/s], a lever arm's taken off. |
| `R_vel` | Covariance of the reading [(m/s)²]. |
| `age` | Time since the reading was taken, up to the last IMU sample [s]. |

- `update_velocity(v_meas, R_vel, age, gate);`: Corrects the state with a velocity reading at the IMU, unless its NIS passes the gate's threshold.

```cpp
constexpr void update_velocity(const Vec3<T>& v_meas,
                               const Covariance& R_vel,
                               T age,
                               const design::InnovationGate<T>& gate);
```

| Argument | Meaning |
| --- | --- |
| `v_meas` | Velocity in the navigation frame [m/s], a lever arm's taken off. |
| `R_vel` | Covariance of the reading [(m/s)²]. |
| `age` | Time since the reading was taken, up to the last IMU sample [s]. |
| `gate` | The largest NIS taken, a χ² quantile for 3 degrees of freedom. |

- `update_heading(psi_meas, R_psi, age, body_axis);`: Corrects the state with a heading reading, such as a dual-antenna GNSS receiver's.

```cpp
constexpr void update_heading(T psi_meas,
                              const Matrix<1, 1, T>& R_psi,
                              T age,
                              const Vec3<T>& body_axis = Vec3<T>{T{1}, T{0}, T{0}});
```

| Argument | Meaning |
| --- | --- |
| `psi_meas` | Heading of the body axis [rad], from north toward east. |
| `R_psi` | Variance of the heading [rad²], a 1×1 matrix. |
| `age` | Time since the reading was taken, up to the last IMU sample [s]. |
| `body_axis` | Axis the heading is of, in the body frame (default: +x, forward). |

- `update_heading(psi_meas, R_psi, age, gate, body_axis);`: Corrects the state with a heading reading, unless its NIS passes the gate's threshold.

```cpp
constexpr void update_heading(T psi_meas,
                              const Matrix<1, 1, T>& R_psi,
                              T age,
                              const design::InnovationGate<T>& gate,
                              const Vec3<T>& body_axis = Vec3<T>{T{1}, T{0}, T{0}});
```

| Argument | Meaning |
| --- | --- |
| `psi_meas` | Heading of the body axis [rad], from north toward east. |
| `R_psi` | Variance of the heading [rad²], a 1×1 matrix. |
| `age` | Time since the reading was taken, up to the last IMU sample [s]. |
| `gate` | The largest NIS taken, a χ² quantile for 1 degree of freedom. |
| `body_axis` | Axis the heading is of, in the body frame (default: +x, forward). |

- `update_orientation(q_meas, R_att, age);`: Corrects the state with an orientation reading, such as a motion-capture system's.

```cpp
constexpr void update_orientation(const Quaternion<T>& q_meas, const Covariance& R_att, T age);
```

| Argument | Meaning |
| --- | --- |
| `q_meas` | Orientation, body to navigation frame, normalized here. One of zeros is refused. |
| `R_att` | Covariance of its rotation error in the body frame [rad²]. |
| `age` | Time since the reading was taken, up to the last IMU sample [s]. |

- `update_orientation(q_meas, R_att, age, gate);`: Corrects the state with an orientation reading, unless its NIS passes the gate's threshold.

```cpp
constexpr void update_orientation(const Quaternion<T>& q_meas,
                                  const Covariance& R_att,
                                  T age,
                                  const design::InnovationGate<T>& gate);
```

| Argument | Meaning |
| --- | --- |
| `q_meas` | Orientation, body to navigation frame, normalized here. One of zeros is refused. |
| `R_att` | Covariance of its rotation error in the body frame [rad²]. |
| `age` | Time since the reading was taken, up to the last IMU sample [s]. |
| `gate` | The largest NIS taken, a χ² quantile for 3 degrees of freedom. |

- `reset(x0, P0);`: Restarts from a state and a covariance now, and forgets the samples and the readings held.

```cpp
constexpr bool reset(const INSState<T>& x0, const Matrix<kInsErrorDim, kInsErrorDim, T>& P0);
```

| Argument | Meaning |
| --- | --- |
| `x0` | The state. |
| `P0` | Covariance of its error: orientation, velocity, position, gyroscope bias, accelerometer bias. |

Returns: True when it restarted. False, with nothing changed, where the navigator's `reset(x0, P0)` refuses them.

- `set_process_noise(Q);`: Replaces the process noise, for every step still held too.

```cpp
constexpr bool set_process_noise(const Matrix<kInsErrorDim, kInsErrorDim, T>& Q);
```

| Argument | Meaning |
| --- | --- |
| `Q` | The noise as the navigator's constructor takes it, a density on the rate of the error state. |

Returns: False, with nothing changed, for a Q that is not positive semidefinite and finite.

- `valid();`: Returns true when it runs: the navigator is `valid()`, and the step's length finite and positive.

```cpp
constexpr bool valid() const;
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type. |
| `N` | Steps between the navigator and the present, from `Lookback<N>{}`. |
| `R` | Readings held at once, from `HeldReadings<R>{}`, 8 when it is left out. |

## Algorithm

Each step's samples are integrated once, from the identity and without gravity, into a rotation, a velocity change, and a position change, with the biases of the moment taken off (preintegration, as Lupton's and Forster's). The error-state filter runs at the delayed horizon alone, one step at a time, and splits a step at a reading's epoch. The steps since carry the horizon's state to now, each corrected to first order for a bias that has changed since. With no reading, the state is that of `INSNavigator` to rounding. PX4's EKF2 runs its filter at a delayed horizon too, and pulls a second integrator toward it with a complementary filter, where this composes the steps exactly.

## References

- "Visual-Inertial-Aided Navigation for High-Dynamic Motion in Built Environments Without Initial Conditions" (Lupton and Sukkarieh, 2012)
- "On-Manifold Preintegration for Real-Time Visual-Inertial Odometry" (Forster et al., 2017), §VI
- "Recursive Attitude Estimation in the Presence of Multi-rate and Multi-delay Vector Measurements" (Khosravian et al., 2015)
