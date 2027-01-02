# design::five_bar

Designs a five-bar linkage from its link lengths, checked to have points that both arms reach.

Header <damp/kinematics/five_bar.hpp>, Category Robot kinematics

## Description

- `design::five_bar(geometry);`: Designs a five-bar linkage from its geometry, checked for `FiveBar` to run.

```cpp
template<typename T>
constexpr FiveBarResult<T> design::five_bar(const kinematics::FiveBarGeometry<T>& geometry);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `geometry` | `kinematics::FiveBarGeometry<T>` | The linkage and its motors' limits. |

## Output arguments

The linkage, a `FiveBarResult` for a `kinematics::FiveBar` to run.

| Member | Meaning |
| --- | --- |
| `geometry` | The linkage. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or `invalid_parameter`. |

#### Functions

- `as<U>();`: Converts to another scalar type.

```cpp
template<typename U>
constexpr FiveBarResult<U> as() const;
```

The result runs as `FiveBar`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | A length that is not finite and positive, limits that are not a box, or motors so far apart that no point is in reach of both arms. |

## Examples

coordinated_joints

Five-bar dispenser: two motors that arrive together, then draw a straight line in the least time, as the firmware deploys them
