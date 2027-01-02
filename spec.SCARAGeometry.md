# SCARAGeometry

Describes the links of a series SCARA, for `design::scara_arm`.

Header <damp/kinematics/scara.hpp>, Category Robot kinematics

## Fields

```cpp
kinematics::SCARAGeometry{.link1 = …, .link2 = …, .base_height = …, .z_stroke = …, .tool = …, .joint_limit = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.link1` | `T` | Shoulder link length (a₁), > 0. |
| `.link2` | `T` | Elbow link length (a₂), > 0. |
| `.base_height` | `T` | Height of the arm's plane above the base (d₁). |
| `.z_stroke` | `T` | Travel of the vertical axis, > 0: it raises the tool from `base_height`. |
| `.tool` | `T` | Fixed tool offset along +z (d₄). |
| `.joint_limit` | `T` | The revolute joints' limit, ± [rad]. |

## Example call

```cpp
constexpr auto kRes = design::scara_arm(kinematics::SCARAGeometry{.link1 = …, .link2 = …, .base_height = …, .z_stroke = …, .tool = …, .joint_limit = …});
```

## Designs

- `design::scara_arm` its `geometry` argument
