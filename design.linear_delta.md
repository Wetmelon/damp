# design::linear_delta

Designs a linear delta, three rods on vertical carriages, checked to have points that all three reach.

Header <damp/kinematics/delta.hpp>, Category Robot kinematics

## Example

```cpp
constexpr kinematics::LinearDelta robot{design::linear_delta(kinematics::LinearDeltaGeometry{
    .base_radius = 120.0, .effector_radius = 30.0, .rod_length = 250.0, .limits = {.lower = 0.0, .upper = 600.0}})};
```

## Description

- `design::linear_delta(geometry);`: Designs the robot from its geometry.

```cpp
template<typename T>
constexpr LinearDeltaResult<T> design::linear_delta(
    const kinematics::LinearDeltaGeometry<T>& geometry);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `geometry` | `kinematics::LinearDeltaGeometry<T>` | The robot and its carriages' limits. |

## Output arguments

The robot, a `LinearDeltaResult` for a `kinematics::LinearDelta` to run.

| Member | Meaning |
| --- | --- |
| `geometry` | The robot. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or `invalid_parameter`. |

#### Functions

- `as<U>();`: Converts to another scalar type.

```cpp
template<typename U>
constexpr LinearDeltaResult<U> as() const;
```

The result runs as `LinearDelta`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | A length that is not finite and positive (`effector_radius` may be 0), limits that are not a box, equal base and effector radii, whose rods are parallel and hold no position, or rods so short that no point is in reach of all three. |
