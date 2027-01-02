# SphericalWristGeometry

Describes the links of a 6R elbow arm with a spherical wrist, for `design::arm_spherical_wrist`.

Header <damp/kinematics/serial_arm.hpp>, Category Robot kinematics

## Fields

```cpp
kinematics::SphericalWristGeometry{.base_height = …, .upper_arm = …, .forearm = …, .tool = …, .joint_limit = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.base_height` | `T` | Height of the shoulder above the base (d₁). |
| `.upper_arm` | `T` | Shoulder to elbow (a₂), > 0. |
| `.forearm` | `T` | Elbow to wrist (d₄), > 0. |
| `.tool` | `T` | Wrist to tool flange along the approach axis (d₆). |
| `.joint_limit` | `T` | Every joint's limit, ± [rad]. |

## Example call

```cpp
constexpr auto kRes = design::arm_spherical_wrist(kinematics::SphericalWristGeometry{.base_height = …, .upper_arm = …, .forearm = …, .tool = …, .joint_limit = …});
```

## Designs

- `design::arm_spherical_wrist` its `geometry` argument
