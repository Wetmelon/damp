# FiveBarGeometry

Describes a symmetric five-bar linkage: its links, the spacing of its two motors, and their limits.

Header <damp/kinematics/five_bar.hpp>, Category Robot kinematics

## Description

The motors are on the x axis, at ±`base_separation`/2, and the end-effector works above them (y > 0) by default.

## Fields

```cpp
kinematics::FiveBarGeometry{.base_separation = …, .proximal = …, .distal = …, .limits = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.base_separation` | `T` | Distance between the two motors' axes, > 0. |
| `.proximal` | `T` | Length of the links the motors drive, > 0. |
| `.distal` | `T` | Length of the links that meet at the end-effector, > 0. |
| `.limits` | `Bounds<2, T>` | The motors' angles {left, right}, from +x [rad] (default none). |

## Example call

```cpp
constexpr auto kRes = design::five_bar(kinematics::FiveBarGeometry{.base_separation = …, .proximal = …, .distal = …, .limits = …});
```

## Designs

- `design::five_bar` its `geometry` argument
