# Delta geometry

Solves the two delta robots: `RotaryDelta`, driven by three servos, and `LinearDelta`, by three carriages.

Header <damp/kinematics/delta.hpp>, Category Robot kinematics

## Overview

Three arms hold the platform level at a point below the base. Both maps are in closed form, and either may have no solution. The platform is below the base (z < 0) on a rotary delta, and below the carriages on a linear one.

## kinematics::RotaryDeltaGeometry

Describes a rotary delta: its two platforms, its arms, its rods, and the servos' limits.

| Field | Type | Meaning |
| --- | --- | --- |
| `base_side` | `T` | Side of the triangle whose sides hold the servo axes, > 0. |
| `effector_side` | `T` | The same triangle's side on the platform, > 0. |
| `upper_arm` | `T` | Servo axis to elbow, > 0. |
| `forearm` | `T` | Elbow to platform, > 0. |
| `limits` | `Bounds<1, T>` | Every servo's angle, from the horizontal, positive down [rad] (default none). |

- `valid();`: Returns true when all four lengths are finite and positive and the limits are a box.

```cpp
constexpr bool valid() const;
```

- `as<U>();`: Converts to another scalar type.

```cpp
template<typename U>
constexpr RotaryDeltaGeometry<U> as() const;
```

## kinematics::LinearDeltaGeometry

Describes a linear delta: its towers, its platform, its rods, and the carriages' limits.

| Field | Type | Meaning |
| --- | --- | --- |
| `base_radius` | `T` | Radius of the circle of the towers, > 0. |
| `effector_radius` | `T` | Radius of the circle of the platform's joints, ≥ 0. |
| `rod_length` | `T` | Carriage to platform, > 0. |
| `limits` | `Bounds<1, T>` | Every carriage's height (default none). |

- `valid();`: Returns true when `base_radius` and `rod_length` are positive, `effector_radius` is not negative, all are finite, and the limits are a box.

```cpp
constexpr bool valid() const;
```

- `as<U>();`: Converts to another scalar type.

```cpp
template<typename U>
constexpr LinearDeltaGeometry<U> as() const;
```
