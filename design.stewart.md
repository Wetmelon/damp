# design::stewart

Designs a Stewart platform (a hexapod) from its twelve anchors, checked to stand at its home pose.

Header <damp/kinematics/stewart.hpp>, Category Robot kinematics

## Description

- `design::stewart(geometry);`: Designs the platform from its anchors.

```cpp
template<typename T = double>
constexpr StewartResult<T> design::stewart(const kinematics::StewartGeometry<T>& geometry);
```

At home every leg must be within its limits, and the legs must hold the platform. A platform whose anchors are a scaled copy of the base's, leg for leg, can twist freely at every pose, and is refused.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `geometry` | `kinematics::StewartGeometry<T>` | The rig geometry. |

## Output arguments

The platform, a `StewartResult` for a `kinematics::StewartPlatform` to run.

| Member | Meaning |
| --- | --- |
| `geometry` | The rig. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok; `invalid_parameter` (geometry, home outside the legs' limits) or singular (home Jacobian). |

#### Functions

- `as<U>();`: Converts to another scalar type.

```cpp
template<typename U>
constexpr StewartResult<U> as() const;
```

The result runs as `StewartPlatform`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | A geometry that is not `valid()`, or a leg outside its limits at home. |
| `singular` | A home pose the legs do not hold. |

## Algorithm

The Jacobian at home, its angular columns divided by the platform's radius so that every entry is unitless, must have |det J| above 64·ε times the product of its row norms (Hadamard's bound).
