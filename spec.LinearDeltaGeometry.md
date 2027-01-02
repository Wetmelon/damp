# LinearDeltaGeometry

Describes a linear delta: its towers, its platform, its rods, and the carriages' limits.

Header <damp/kinematics/delta.hpp>, Category Robot kinematics

## Fields

```cpp
kinematics::LinearDeltaGeometry{.base_radius = …, .effector_radius = …, .rod_length = …, .limits = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.base_radius` | `T` | Radius of the circle of the towers, > 0. |
| `.effector_radius` | `T` | Radius of the circle of the platform's joints, ≥ 0. |
| `.rod_length` | `T` | Carriage to platform, > 0. |
| `.limits` | `Bounds<1, T>` | Every carriage's height (default none). |

## Example call

```cpp
constexpr auto kRes = design::linear_delta(kinematics::LinearDeltaGeometry{.base_radius = …, .effector_radius = …, .rod_length = …, .limits = …});
```

## Designs

- `design::linear_delta` its `geometry` argument
