# Poses and solutions

Defines `Pose`, a rigid body's position and orientation, which the kinematics share. Defines what a kinematic solve returns: its values, and whether they answer it.

Header <damp/kinematics/pose.hpp>, Header <damp/kinematics/solution.hpp>, Category Robot kinematics

## Overview

A Pose is a translation and a unit quaternion. `a * b` places the pose `b`, given in the frame of `a`, in the frame that `a` is given in: with `a` the arm's base in the world and `b` the tool in the base, it is the tool in the world. `transform_point(p)` does so for a point.

It takes 7 scalars where a 4×4 homogeneous matrix takes 16, and about half the multiplications to compose. `to_transform4()` and `from_transform4()` convert for code that uses the matrix.

Every inverse returns a `JointSolution`, and every forward map that can fail a Solution. Test it before you command the joints: `if (const auto q = arm.inverse(target, seed)) { drive(q.values); }`.

An inverse kinematics of your own, for a path planner, returns one too:

```cpp
const auto ik = [](const Vec3<double>& p) -> kinematics::JointSolution<2> {
    return {.values = {p[0] + p[1], p[0] - p[1]}, .status = kinematics::SolutionStatus::ok};
};
```

## Translation3

Holds a translation in space, a Vec3 with names of its own.

- `distance(other);`: Returns the distance to another translation.

```cpp
constexpr T distance(const Translation3& other) const;
```

## Pose

Holds a rigid-body pose, a translation and a unit quaternion.

| Field | Type | Meaning |
| --- | --- | --- |
| `orientation` | `Quaternion<T>` | From this frame's axes to the parent's, of norm 1. |
| `translation` | `Translation3<T>` | This frame's origin in the parent. |

- `operator*(rhs);`: Composes two poses: `*this * rhs` places `rhs` in this pose's frame (see file note).

```cpp
constexpr Pose operator*(const Pose& rhs) const;
```

- `transform_point(p);`: Returns a point of this pose's local frame in the parent frame.

```cpp
constexpr Vec3<T> transform_point(const Vec3<T>& p) const;
```

- `inverse();`: Returns the inverse pose (assumes a unit quaternion).

```cpp
constexpr Pose inverse() const;
```

- `to_transform4();`: Converts to a 4×4 homogeneous transform.

```cpp
constexpr Transform4<T> to_transform4() const;
```

- `as<U>();`: Converts to another scalar type. Designated initializers follow declaration order: orientation, then translation.

```cpp
template<typename U>
constexpr Pose<U> as() const;
```

- `identity();`: Returns the identity pose: the origin, with no rotation.

```cpp
static constexpr Pose identity();
```

- `from_transform4(tf);`: Converts from a 4×4 homogeneous transform.

```cpp
static constexpr Pose from_transform4(const Transform4<T>& tf);
```

## kinematics::ToolAim

Holds where the end of a tool is to be and which way the tool points, with its turn about that direction left free.

It is the target of a tool that is the same all round: a welding torch, a glue nozzle, a mill, or a drill. The tool points along the z axis of an arm's last frame, out of the flange. `SerialArm::inverse` takes it in place of a Pose, and `trajectory::ToolPath` gives one for each point of a seam.

| Field | Type | Meaning |
| --- | --- | --- |
| `point` | `Vec3<T>` | The tool's end, in the base frame. |
| `direction` | `Vec3<T>` | The way the tool points, in the base frame, of any length but 0. |

- `as<U>();`: Converts to another scalar type.

```cpp
template<typename U>
constexpr ToolAim<U> as() const;
```

## kinematics::Solution

Holds the answer of a kinematic solve, true where its status is ok.

| Field | Type | Meaning |
| --- | --- | --- |
| `values` | `V` | The values found, read by what status says of them. |
| `status` | `SolutionStatus` | How the solve ended. |
| `residual` | `T` | The error an iterative solve left, in its tolerance's unit; 0 for a closed form. |

## kinematics::SolutionStatus

Names how a kinematic solve ended.

| Value | Meaning |
| --- | --- |
| `ok` | The values answer it, inside the machine's limits. |
| `out_of_reach` | No values do: the target is past the links, or the links do not close. The values are not an answer. |
| `outside_limits` | The values answer it, and one is outside its actuator's limits. |
| `not_converged` | An iterative solve ended short of its tolerance: the values are the best it found. |
| `invalid` | Not solved: the machine is not `valid()`, or an input is not finite or not in its range. |

## Other names

| Name | What it is |
| --- | --- |
| `kinematics::JointSolution` | Holds the answer of an inverse, one value per joint or actuator: an angle [rad] or a length. |
