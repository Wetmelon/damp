# design::serial_arm

Designs a serial arm of any number of joints, revolute or prismatic, from a row of Denavit–Hartenberg parameters and limits for each.

Header <damp/kinematics/serial_arm.hpp>, Category Robot kinematics

## Example

```cpp
// Two links in a plane: a row per joint, base first
constexpr kinematics::DHChain<2> kLinks{.joints = {{{.a = 0.4, .lower = -2.0, .upper = 2.0}, {.a = 0.3}}}};
constexpr kinematics::SerialArm arm{design::serial_arm(kLinks)};
```

## Description

- `design::serial_arm(chain);`: Designs the arm from its Denavit–Hartenberg table.

```cpp
template<size_t N, typename T = double>
constexpr SerialArmResult<N, T> design::serial_arm(const kinematics::DHChain<N, T>& chain);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `chain` | `kinematics::DHChain<N, T>` | The arm's joints, base first, and their limits. |

## Output arguments

The arm, a `SerialArmResult` for a `kinematics::SerialArm` to run.

| Member | Meaning |
| --- | --- |
| `chain` | The arm. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or `invalid_parameter` for a chain that is not valid. |

#### Functions

- `as<U>();`: Converts to another scalar type.

```cpp
template<typename U>
constexpr SerialArmResult<N, U> as() const;
```

The result runs as `SerialArm`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | A parameter that is not finite, or a joint's lower limit above its upper one. |

## Examples

arm_on_rail

Six-axis arm on a rail that lays a wavy bead of glue, 3 m long: where its spare joints go, and its moves, as the firmware deploys them
