# RotaryDeltaGeometry

Describes a rotary delta: its two platforms, its arms, its rods, and the servos' limits.

Header <damp/kinematics/delta.hpp>, Category Robot kinematics

## Fields

```cpp
kinematics::RotaryDeltaGeometry{.base_side = …, .effector_side = …, .upper_arm = …, .forearm = …, .limits = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.base_side` | `T` | Side of the triangle whose sides hold the servo axes, > 0. |
| `.effector_side` | `T` | The same triangle's side on the platform, > 0. |
| `.upper_arm` | `T` | Servo axis to elbow, > 0. |
| `.forearm` | `T` | Elbow to platform, > 0. |
| `.limits` | `Bounds<1, T>` | Every servo's angle, from the horizontal, positive down [rad] (default none). |

## Example call

```cpp
constexpr auto kRes = design::rotary_delta(kinematics::RotaryDeltaGeometry{.base_side = …, .effector_side = …, .upper_arm = …, .forearm = …, .limits = …});
```

## Designs

- `design::rotary_delta` its `geometry` argument
