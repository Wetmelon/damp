# Arm posture

Says where an arm with more joints than its task needs keeps the spare ones: `Posture`, for `SerialArm::inverse` and `SerialArm::follow`.

Header <damp/kinematics/posture.hpp>, Category Overactuated systems

## kinematics::Posture

Says where an arm with spare joints keeps them: the joint values to stay near, and what it costs each joint to be away from them.

An arm with more joints than its task needs reaches a target in many ways: a six-axis arm on a rail, an arm beside a rotating bed, or a six-axis arm whose tool may turn about itself (a `ToolAim`). Of them all, `SerialArm::inverse` takes the one that costs the least, the sum of each joint's weight times the square of its distance from the posture, inside the joints' limits.

```cpp
// A rail [m], then six joints [rad]: the elbow bent, and 0.3 m of the rail costs as much as 1 rad
constexpr kinematics::Posture kAtWork{.joints = {0.0, 0.0, 0.6, -0.9, 0.0, 0.8, 0.0}, .weights = {11.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0}};
const auto q = arm.inverse(target, q_now, kAtWork);
```

Only the ratios of the weights matter. To compare a slide with an angle, give each joint 1/d², with d the distance that is as bad on one joint as on another. A heavier weight leaves more of the work to the other joints.

The weights say which joints move, and not how long a move takes: `design::topp` finds the least time for the joints that the inverse gives it.

| Field | Type | Meaning |
| --- | --- | --- |
| `joints` | `damp::array<T, N>` | The joint values to stay near, [rad] or a length. They may be outside the limits. |
| `weights` | `damp::array<T, N>` | What each joint's distance from them costs, squared [1/rad² or 1/length²], > 0 (default 1, a unit of length then costing as much as 1 rad). |

- `valid();`: Returns true when every value is finite and every weight positive.

```cpp
constexpr bool valid() const;
```

- `as<U>();`: Converts to another scalar type.

```cpp
template<typename U>
constexpr Posture<N, U> as() const;
```
