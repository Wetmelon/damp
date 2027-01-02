# design::topp

Plans the least-time move of a tool along a path through your inverse kinematics, under each joint's velocity and acceleration limits (TOPP).

Header <damp/trajectory/topp.hpp>, Category Trajectories

## Example

```cpp
// A seam, as u goes from 0 to 1, with the tool straight above it
const auto                 seam = [](double u) { return Vec3<double>{0.5 - (0.2 * u), -0.2 + (0.5 * u), 0.25}; };
const trajectory::ToolPath path{seam, Vec3<double>{0.0, 0.0, 1.0}};

constexpr design::JointLimits kJoints{.velocity = {2.0, 2.0, 2.5, 3.0, 3.0, 3.0}, .acceleration = {10.0, 10.0, 15.0, 20.0, 20.0, 20.0}};

trajectory::Trajectory move{design::topp<64>(path, arm.follow(q_now), path.length(), kJoints)};
const auto joints = move.step(dt); // each tick: a TrajectoryState for each joint
```

## Description

- `design::topp<NGrid>(path, ik, length, opts...);`: Designs the move, with every point of it at some joint's velocity or acceleration limit.

```cpp
template<size_t NGrid, typename PathFn, typename IkFn, damp::floating_point T, typename... Opts>
constexpr auto design::topp(const PathFn& path, const IkFn& ik, T length, const Opts&... opts);
```

The inverse kinematics is solved here, at NGrid points of the path, and the joints are stored there: the move that Trajectory plays calls none, and its tick costs the same at every point. Nothing limits the jerk: the acceleration steps at the grid points. Where that excites the machine, `design::cartesian_move` has a jerk limit along the path.

#### Choosing NGrid

As for `design::cartesian_move`: `joints.position_error` is how far each joint is off the inverse kinematics between the grid points, 64 points do for a gentle path, and a design in float is better at 64 points than at 256.

#### At compile time

The inverse kinematics is most of the work: it is solved 2·NGrid − 1 times. With one in closed form, as `FiveBar::inverse` is, a `constexpr` move of two joints is within g++'s and clang's default limits at 256 points. `SerialArm::inverse` iterates: a four-joint arm is past g++'s limit at 32 points, and past clang's at 4. Plan that move at start-up, or raise the limit with `-fconstexpr-ops-limit=` on g++ or `-fconstexpr-steps=` on clang.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `NGrid` | template argument, `size_t` | Points on the path the move is timed at (≥ 2). |
| `path` | `PathFn` | Path geometry, a callable from the arc length s ∈ [0, length] to a task point: a `trajectory::LinearPath`, a `trajectory::ToolPath`, or your own. |
| `ik` | `IkFn` | Inverse kinematics, a callable from a task point to a `kinematics::JointSolution`, on one branch along the path: `arm.follow(q_now)` of a `kinematics::SerialArm`, or your own. |
| `length` | `T` | Path length [LU], whose scalar the move is planned in. |
| `opts` | `Opts...` | The `JointLimits`, and `PathSpeeds` where an end is not at rest, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Joints

- `JointLimits`: Limits the velocity and the acceleration of each joint that moves a tool along a path.

#### On design::topp

One entry per joint of the inverse kinematics. The call needs one.

Read more about JointLimits →

### Ends of the path

- `PathSpeeds`: Sets the tool's speed along the path at each end of a `design::topp` move, at rest where left out.
Read more about PathSpeeds →

## Output arguments

The move (`TOPPResult`), with `success` and `status`.

The result runs as `Trajectory`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | A limit left out, not positive or not finite, a `length` that is not, a point of the path the inverse kinematics does not reach (`joints.reachable` is false), an end speed that is negative, above what the limits allow there, or out of reach of the other end, or a path on which a joint jumps: an angle that wraps at ±π, an inverse that changes branch, or a joint too fast for NGrid points (`joints.position_error` is then large). An arm's `follow` goes on through ±π. In your own, keep an angle near the one before it, by whole turns. The move holds the path's start. |
| `not_converged` | The schedule does not keep the limits to the rounding of T. |

## Algorithm

Reachability on the path grid, after TOPP-RA. With $x = \dot s^2$ and $\ddot s$ constant on each cell, $\ddot s = (x_{i+1} - x_i)/(2h)$ and each joint's limits are linear in x at both ends of the cell. A backward pass finds at each point the interval of x from which the end can be reached within every limit, by exact projection of the cell's bands; a forward pass then takes the greatest $x_{i+1}$ inside the next one. A cell takes $2h/(\dot s_i + \dot s_{i+1})$.

Each acceleration is a parabola across a cell, limited through its three Bernstein coefficients, and each velocity through the greatest slope on the cells beside the point. So the joints stay within their limits at every time and not only at the grid points, to the rounding of T, and a check of every cell comes before `ok`. What that costs over the true least time falls as 1/NGrid.

## References

- "A New Approach to Time-Optimal Path Parameterization Based on Reachability Analysis" (Pham & Pham, 2018), §III
- "Time-Optimal Control of Robotic Manipulators Along Specified Paths" (Bobrow, Dubowsky & Gibson, 1985)

## Examples

coordinated_joints

Five-bar dispenser: two motors that arrive together, then draw a straight line in the least time, as the firmware deploys them

corexy

CoreXY printer on springy belts: the least-time lap around a vase's wall, and an LQG for each axis, as the firmware deploys them

six_axis_arm

Six-axis arm that welds the seam between two pipes: its moves, and one LQG for its six joints, as the firmware deploys them
