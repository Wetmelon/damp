# design::scara_arm

Designs a series SCARA (RRPR) from its link lengths, as a chain of four joints for `SerialArm` to run.

Header <damp/kinematics/scara.hpp>, Category Robot kinematics

## Example

```cpp
constexpr kinematics::SerialArm arm{design::scara_arm(
    kinematics::SCARAGeometry{.link1 = 0.4, .link2 = 0.3, .base_height = 0.2, .z_stroke = 0.15})};
```

## Description

- `design::scara_arm(geometry);`: Designs the arm from its links and its slide.

```cpp
template<typename T>
constexpr SerialArmResult<4, T> design::scara_arm(const kinematics::SCARAGeometry<T>& geometry);
```

The joints are the shoulder, the elbow, the slide, from 0 to `z_stroke`, and the wrist. Solve its inverse with `TaskAxes::position_yaw()`.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `geometry` | `kinematics::SCARAGeometry<T>` | The links, the stroke, and the revolute joints' limit. |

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
| `invalid_parameter` | A link or a stroke that is not positive, or a value that is not finite. |
