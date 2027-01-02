# design::cartesian_move

Plans a tool's move along a path through your inverse kinematics, slowed until every joint is within its limits.

Header <damp/trajectory/cartesian_move.hpp>, Category Trajectories

## Example

```cpp
// A seam, as u goes from 0 to 1, with the tool straight above it
const auto                 seam = [](double u) { return Vec3<double>{0.5 - (0.2 * u), -0.2 + (0.5 * u), 0.25}; };
const trajectory::ToolPath path{seam, Vec3<double>{0.0, 0.0, 1.0}};

constexpr design::JointLimits kJoints{.velocity = {2.0, 2.0, 2.5, 3.0, 3.0, 3.0}, .acceleration = {10.0, 10.0, 15.0, 20.0, 20.0, 20.0}};

trajectory::Trajectory move{design::cartesian_move<64>(
    path, arm.follow(q_now), path.length(), design::VelocityLimit{0.5}, design::AccelerationLimit{2.0}, design::JerkLimit{40.0}, kJoints
)};
const auto joints = move.step(dt); // each tick: a TrajectoryState for each joint
```

## Description

- `design::cartesian_move<NGrid>(path, ik, length, opts...);`: Designs the move, with an S-curve along the path that is slowed as a whole.

```cpp
template<size_t NGrid, typename PathFn, typename IkFn, damp::floating_point T, typename... Opts>
constexpr auto design::cartesian_move(const PathFn& path,
                                      const IkFn& ik,
                                      T length,
                                      const Opts&... opts);
```

The tool's speed along the path is an S-curve under the `VelocityLimit`, the `AccelerationLimit`, and the `JerkLimit`, at rest at both ends, and each joint keeps its `JointLimits`. The inverse kinematics is solved here, at NGrid points of the path, and the joints are stored there: the move that Trajectory plays calls none, and its tick costs the same at every point. Where a joint would exceed a limit the whole timeline is slowed by one factor K, so the slowest point sets the pace: a line close to a singularity crawls all the way, which `design::topp` does not.

#### Choosing NGrid

Between the grid points the joints are interpolated, so the tool leaves the path by a little: `joints.position_error` is how much, in each joint's unit, and it falls as 1/NGrid⁴. 64 points do for a path the joints turn over gently, and a path near a singularity needs more. A design in float is better at 64 points than at 256: the rounding of the positions is in the curvature, as $12\,\varepsilon |q| (N_{grid}/L)^2$, and slows the move. Design in double and convert with `.as<float>()`.

#### At compile time

As for `design::topp`: a `constexpr` move with an inverse kinematics in closed form is within the compilers' default limits, and one on `SerialArm::inverse`, which iterates, is not at a useful NGrid.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `NGrid` | template argument, `size_t` | Points on the path the joints are stored at (≥ 2). |
| `path` | `PathFn` | Path geometry, a callable from the arc length s ∈ [0, length] to a task point: a `LinearPath`, a `ToolPath`, or your own. |
| `ik` | `IkFn` | Inverse kinematics, a callable from a task point to a `kinematics::JointSolution`, on one branch along the path: `arm.follow(q_now)` of a `kinematics::SerialArm`, or your own. |
| `length` | `T` | Path length [LU], whose scalar the move is planned in. |
| `opts` | `Opts...` | The tool's limits along the path, and the `JointLimits`, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits, for the least time

- `VelocityLimit`: Limits the velocity of a move, |v| ≤ max.

#### On design::cartesian_move

The tool's speed along the path, a number, before the joints slow it. The call needs one.

Read more about VelocityLimit →

- `AccelerationLimit`: Limits the acceleration of a move, |a| ≤ max, where it speeds up, and where it slows down unless a `DecelerationLimit` is there.

#### On design::cartesian_move

The tool's along the path, a number. The call needs one.

Read more about AccelerationLimit →

- `DecelerationLimit`: Limits the acceleration where a move slows down, for an axis that brakes harder or softer than it speeds up.

#### On design::cartesian_move

The `AccelerationLimit`'s where left out.

Read more about DecelerationLimit →

- `JerkLimit`: Limits the jerk of a move, |j| ≤ max, which makes it an S-curve.

#### On design::cartesian_move

The tool's along the path, a number, which makes the S-curve. The call needs one.

Read more about JerkLimit →

### Joints

- `JointLimits`: Limits the velocity and the acceleration of each joint that moves a tool along a path.

#### On design::cartesian_move

One entry per joint of the inverse kinematics. The call needs one.

Read more about JointLimits →

## Output arguments

The move (`CartesianMoveResult`), with `success` and `status`.

The result runs as `Trajectory`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | A limit left out, not positive or not finite, a `length` that is not, a point of the path the inverse kinematics does not reach (`joints.reachable` is false), or a path on which a joint jumps: an angle that wraps at ±π, an inverse that changes branch, or a joint too fast for NGrid points (`joints.position_error` is then large). An arm's `follow` goes on through ±π. In your own, keep an angle near the one before it, by whole turns. The move holds the path's start. |

## Algorithm

Slowing time by K divides the joints' velocities by K and their accelerations by K², so $K = \max(1, \max_i |\dot q_i|/v_i, \sqrt{\max_i |\ddot q_i|/a_i})$. Both maxima are bounds over every stretch between samples (`detail::add_limit_use`), so the joints stay within their limits at every time and not only at the grid points, to the rounding of T. The bounds are above the maxima by a share that falls as 1/NGrid: about 1 % at 128 points on a path with one gentle curve.

## References

- "Introduction to Robotics" (Craig, 2005), §7.4–7.5, Cartesian-space paths and their joint rates

## Examples

arm_on_rail

Six-axis arm on a rail that lays a wavy bead of glue, 3 m long: where its spare joints go, and its moves, as the firmware deploys them

six_axis_arm

Six-axis arm that welds the seam between two pipes: its moves, and one LQG for its six joints, as the firmware deploys them
