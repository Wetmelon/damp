# design::rotary_delta

Designs a rotary delta, three arms driven by servos, checked to have points that all three reach.

Header <damp/kinematics/delta.hpp>, Category Robot kinematics

## Example

```cpp
constexpr kinematics::RotaryDelta robot{design::rotary_delta(kinematics::RotaryDeltaGeometry{
    .base_side = 200.0, .effector_side = 80.0, .upper_arm = 80.0, .forearm = 280.0, .limits = {.lower = -0.5, .upper = 1.6}})};
if (const auto servos = robot.inverse({10.0, 0.0, -250.0})) { drive(servos.values); }
```

## Description

- `design::rotary_delta(geometry);`: Designs the robot from its geometry.

```cpp
template<typename T>
constexpr RotaryDeltaResult<T> design::rotary_delta(
    const kinematics::RotaryDeltaGeometry<T>& geometry);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `geometry` | `kinematics::RotaryDeltaGeometry<T>` | The robot and its servos' limits. |

## Output arguments

The robot, a `RotaryDeltaResult` for a `kinematics::RotaryDelta` to run.

| Member | Meaning |
| --- | --- |
| `geometry` | The robot. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or `invalid_parameter`. |

#### Functions

- `as<U>();`: Converts to another scalar type.

```cpp
template<typename U>
constexpr RotaryDeltaResult<U> as() const;
```

The result runs as `RotaryDelta`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | A length that is not finite and positive, limits that are not a box, or arms so short that no point is in reach of all three. |
