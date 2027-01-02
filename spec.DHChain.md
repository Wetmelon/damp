# DHChain

Describes an arm by its N joints and the links between them, base first, in Denavit–Hartenberg parameters.

Header <damp/kinematics/serial_arm.hpp>, Category Robot kinematics

## Fields

```cpp
kinematics::DHChain{.joints = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.joints` | `damp::array<DHJoint<T>, N>` | The joints, base first. |

## Example call

```cpp
constexpr auto kRes = design::serial_arm(kinematics::DHChain{.joints = …});
```

## Designs

- `design::serial_arm` its `chain` argument

- `design::serial_arm_pose` its `chain` argument
