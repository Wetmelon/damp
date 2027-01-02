# design::arm_spherical_wrist

Designs a six-axis elbow arm with a spherical wrist from its link lengths, as a chain for `SerialArm` to run.

Header <damp/kinematics/serial_arm.hpp>, Category Robot kinematics

## Description

- `design::arm_spherical_wrist(geometry);`: Designs the arm from its four lengths.

```cpp
template<typename T>
constexpr SerialArmResult<6, T> design::arm_spherical_wrist(
    const kinematics::SphericalWristGeometry<T>& geometry);
```

The base turns about the vertical, the shoulder and the elbow bend in a plane, and the last three axes, roll, pitch, and roll, meet at the wrist.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `geometry` | `kinematics::SphericalWristGeometry<T>` | The link lengths and the joints' limit. |

## Output arguments

The arm, a `SerialArmResult` for a `kinematics::SerialArm` to run.

| Member | Meaning |
| --- | --- |
| `chain` | The arm. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or `invalid_parameter` for a chain that is not valid. |

#### Functions

- `as<U>();`: Converts to another scalar type.

```cpp
template<typename U>
constexpr SerialArmResult<N, U> as() const;
```

The result runs as `SerialArm`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | An upper arm or a forearm that is not positive, or a value that is not finite. |

## Examples

arm_on_rail

Six-axis arm on a rail that lays a wavy bead of glue, 3 m long: where its spare joints go, and its moves, as the firmware deploys them

six_axis_arm

Six-axis arm that welds the seam between two pipes: its moves, and one LQG for its six joints, as the firmware deploys them
