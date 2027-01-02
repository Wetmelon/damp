# StewartGeometry

Describes a Stewart platform: its six base anchors, its six platform anchors, its home height, and the legs' limits.

Header <damp/kinematics/stewart.hpp>, Category Robot kinematics

## Description

Leg i joins `base[i]` to `platform[i]`. Home is the platform level at `home_height` above the base.

## Fields

```cpp
kinematics::StewartGeometry{.base = …, .platform = …, .limits = …, .home_height = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.base` | `damp::array<Vec3<T>, kStewartLegs>` | The legs' lower anchors, in the base's frame. |
| `.platform` | `damp::array<Vec3<T>, kStewartLegs>` | The legs' upper anchors, in the platform's frame. |
| `.limits` | `Bounds<1, T>` | A leg's shortest and longest length, ≥ 0 (required). |
| `.home_height` | `T` | Height of the platform's origin above the base's at home. |

## Example call

```cpp
constexpr auto kRes = design::stewart(kinematics::StewartGeometry{.base = …, .platform = …, .limits = …, .home_height = …});
```

## Designs

- `design::stewart` its `geometry` argument
