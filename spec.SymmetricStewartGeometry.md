# SymmetricStewartGeometry

Describes the common symmetric hexagonal rig, for `design::stewart_symmetric`.

Header <damp/kinematics/stewart.hpp>, Category Robot kinematics

## Description

Six base anchors on one circle and six platform anchors on another, each in three pairs 120° apart whose two anchors straddle the pair's direction by ± the half-angle.

## Fields

```cpp
kinematics::SymmetricStewartGeometry{.base_radius = …, .platform_radius = …, .base_half_angle = …, .platform_half_angle = …, .home_height = …, .limits = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.base_radius` | `T` | Base anchor circle's radius, > 0. |
| `.platform_radius` | `T` | Platform anchor circle's radius, > 0. |
| `.base_half_angle` | `T` | Half the angle between the anchors of a base pair [rad]. |
| `.platform_half_angle` | `T` | Half the angle between the anchors of a platform pair [rad]. |
| `.home_height` | `T` | Height of the platform's origin above the base's at home. |
| `.limits` | `Bounds<1, T>` | A leg's shortest and longest length, ≥ 0 (required). |

## Example call

```cpp
constexpr auto kRes = design::stewart_symmetric(kinematics::SymmetricStewartGeometry{.base_radius = …, .platform_radius = …, .base_half_angle = …, .platform_half_angle = …, .home_height = …, .limits = …});
```

## Designs

- `design::stewart_symmetric` its `geometry` argument
