# design::serial_arm_pose

Designs a filter that estimates an arm's joints from an inertial sensor on each link, for a machine without joint encoders, such as an excavator.

Header <damp/kinematics/serial_arm_pose.hpp>, Category Robot kinematics

## Example

```cpp
constexpr auto kPose = design::serial_arm_pose(
    kArm.chain,
    design::ArmPoseNoise{.angle_walk = 0.02, .angle_std = 0.005},
    design::LinkAttitude{.frame = 0, .noise = {.gyro_density = 0.003, .gyro_bias_walk = 1e-4, .accel_std = 0.3}}
);
static constinit kinematics::SerialArmPoseFilter filt{kPose.as<float>()};
```

## Description

- `design::serial_arm_pose(chain, noise, opts...);`: Designs a filter that estimates an arm's joints from an IMU on each link.

```cpp
template<size_t N, typename T, typename Spec, typename... Opts>
constexpr auto design::serial_arm_pose(const kinematics::DHChain<N, T>& chain,
                                       const Spec& noise = Spec{},
                                       const Opts&... opts);
```

The filter's state is the arm's joint vector. The links' gyros give the joints' rates, and something absolute takes out their drift: the same IMUs' accelerometers, with a `LinkLevels`, or an encoder, a length sensor, or a position reading, as often as it comes. It runs as `SerialArmPoseFilter`, at any rate: each tick takes its own dt. The filter holds the options the design is given and nothing for those left out.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `chain` | `kinematics::DHChain<N, T>` | The arm's geometry and joint limits, the chain of a `design::serial_arm`. |
| `noise` | `ArmPoseNoise` | The joints' walk and start, and the readings' deviations. |
| `opts` | `Opts...` | The options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### More

- `LinkAttitude`: Runs an attitude filter on one link's IMU, for an arm whose base tilts or turns.
Read more about LinkAttitude →

- `LinkLevels`: Keeps an arm's joints from drifting by the accelerometer of each link's IMU, with no other sensor.
Read more about LinkLevels →

- `IMUMounts`: Gives each IMU's orientation in its link's DH frame, for IMUs that are not aligned with it.
Read more about IMUMounts →

## Output arguments

The design, a `SerialArmPoseResult` with the chain, the noise, and the options' designs.

| Member | Meaning |
| --- | --- |
| `chain` | The arm. |
| `Q` | Process-noise density on each joint's rate, the diagonal of Q, which each tick integrates over its dt. |
| `P0` | Variance of each joint's start, the diagonal of P₀, which `reset()` returns to. |
| `R_joint` | Variance of one encoder or length reading of each joint (0: none). |
| `R_position` | Variance of one position reading, per axis (0: none). |
| `attitude` | The `LinkAttitude`'s design: none without one. |
| `mounts` | Each IMU's orientation in its link's DH frame: none without `IMUMounts`. |
| `R_level` | Variance of one tick's level of a joint: none without a `LinkLevels`. |
| `places` | Where each IMU sits in its link's DH frame: none without a `LinkLevels` that gives it. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the design failed. |

#### Functions

- `as<U>();`: Converts the design to another scalar type.

```cpp
template<typename U>
constexpr SerialArmPoseResult<N, U, kParts> as() const;
```

The result runs as `SerialArmPoseFilter`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | A chain that is not `valid()`, a `LinkAttitude` on a frame past N or with a gate that is negative or not finite, or a mount or a position that is not finite. |
| `bad_weights` | A deviation or a density that is negative or not finite, an arm with a prismatic joint and no `length_walk` or `initial_length_std`, a `LinkAttitude` with no `accel_std`, or a `LinkLevels` with no `angle_std`. |

## Algorithm

Each joint is a random walk about its integrated gyro rate, so the process noise is a diagonal density, the walks squared, and the start's covariance is diagonal too. A `LinkAttitude`'s filter is the one `design::eskf_imu` gives.

## References

- "Human Joint Angle Estimation with Inertial Sensors and Validation with A Robot Arm" (El-Gohary & McNames, 2015), IEEE Trans. Biomed. Eng. 62(7)

## Examples

excavator

Mini excavator — its arm's pose from an IMU on each link, and its two sticks to the speeds of its cylinders, as the firmware deploys them
