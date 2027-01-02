# Trajectory types

Defines the types the trajectory headers share: a commanded state, and a position with its derivatives. Defines the tool paths `LinearPath`, a straight line, and `ToolPath`, a curve with the tool perpendicular to it, and `JointPath`, the joints along a path as the path planners store them. Follows a moving velocity target online, under velocity, acceleration, and jerk limits: `JerkLimitedAxis`.

Header <damp/trajectory/trajectory_types.hpp>, Header <damp/trajectory/joint_path.hpp>, Header <damp/trajectory/jerk_limited_axis.hpp>, Category Trajectories

## Overview

Every header of the pack includes it. Positions are in your own length unit LU (m, mm, rad, or counts), the same one throughout, and times are in seconds: a velocity is in LU/s and a jerk in LU/s³.

`design::cartesian_move` and `design::topp` solve your inverse kinematics at points of the path while they plan, and store the joints there. The move they give then calls none, and its tick costs the same at every point.

Use it where the move is not known ahead: a joystick, a line speed, or the output of a planner of your own. A move with a known end is planned instead, by scurve.hpp.

## TrajectoryState

Holds the commanded position, velocity, acceleration, and jerk of a motion profile at one time.

Time-domain servo command (feedforward slot), in damp:: as the drives of toolbox/actuator.hpp take it. Caps at jerk — enough for trapezoid / S-curve / cascade FF. Higher-order polys (nonic, …) use `trajectory::Jet` so the type does not grow a snap/crackle field list.

Units match the limits of move_limits.hpp: position [LU], velocity [LU/s], acceleration [LU/s²], jerk [LU/s³]. Time arguments that produce a `TrajectoryState` are in seconds.

| Field | Type | Meaning |
| --- | --- | --- |
| `position` | `T` | Commanded position [LU]. |
| `velocity` | `T` | Commanded velocity [LU/s]. |
| `acceleration` | `T` | Commanded acceleration [LU/s²]. |
| `jerk` | `T` | Commanded jerk [LU/s³] (meaningful for poly / S-curve). |

## trajectory::Jet

Holds a position and its first N − 1 time derivatives: d[k] is the k-th.

$d[0] $ is position, $d[1] $ velocity, $d[2] $ acceleration, … Scales with `N` so septic/nonic (and cam parameter maps) can carry snap and beyond without extending `TrajectoryState`.

| Field | Type | Meaning |
| --- | --- | --- |
| `d` | `damp::array<T, N>` | d[k] = k-th derivative of the scalar sample. |

- `as_trajectory_state();`: Converts to the command type, which stops at the jerk: higher derivatives are dropped, and missing ones are 0.

```cpp
constexpr TrajectoryState<T> as_trajectory_state() const;
```

- `as<U>();`: Converts the jet to another scalar type.

```cpp
template<typename U>
constexpr Jet<N, damp::remove_const_t<U>> as() const;
```

## trajectory::LinearPath

Gives the points of a straight line in space or in the plane, for a path planner.

Its points are what your inverse kinematics takes: a Vec3, or a Vec2 for a planar machine such as a five-bar. The size and the scalar are deduced from the two ends:

```cpp
constexpr trajectory::LinearPath kInSpace{{0.5, -0.2, 0.25}, {0.3, 0.35, 0.3}};
constexpr trajectory::LinearPath kInPlane{{-0.15, 0.30}, {0.15, 0.35}};
```

A path is any callable from the arc length to a point, so an arc or a spline of your own goes in its place.

- `LinearPath();`: Constructs a path of length 0 at the origin.

```cpp
constexpr LinearPath();
```

- `LinearPath(start, end);`: Constructs the segment between two points.

```cpp
constexpr LinearPath(const ColVec<N, T>& start, const ColVec<N, T>& end);
```

- `operator()(s);`: Returns the point at arc length s, which from the length on is the end, bit for bit.

```cpp
constexpr ColVec<N, T> operator()(T s) const;
```

- `length();`: Returns the length of the segment.

```cpp
constexpr T length() const;
```

## trajectory::ToolPath

Gives the points of a curve in space with a tool perpendicular to it, for a path planner: a weld, a bead of glue, or a cut.

Describe the curve, and roughly where the tool comes from:

```cpp
// Round a flange on a plate, with the torch leaning out of the corner by 45°
const auto seam = [](double u) { const auto [s, c] = damp::sincos(u * 6.2832); return Vec3<double>{0.65 + (0.1 * c), 0.1 * s, 0.35}; };
const auto side = [](const Vec3<double>& p) { return Vec3<double>{p[0] - 0.65, p[1], 0.1}; };

const trajectory::ToolPath weld{seam, side};
const auto move = design::cartesian_move<128>(weld, arm.follow(q_now), weld.length(), kSpeed, kAccel, kJerk, kJoints);
```

The curve is a function of a number from 0 at its start to 1 at its end, however it likes to run between them: the path measures its length, so the tool goes along it at the speed that the planner is given. It has to be smooth. At a corner the tool would have to turn on the spot, and the planner refuses the path: plan one for each side of it.

The side is the direction from the curve to the tool, a Vec3 for all of it, such as straight up, or a function of the point. It need not be perpendicular to the curve: the path takes out its share along the curve, and what is left says how the tool leans. A side along the curve says nothing, and the planner refuses a path that has one.

Each point is a `kinematics::ToolAim`, which leaves the tool's turn about itself to the arm.

- `ToolPath(curve, side);`: Constructs the path from the curve, and the side of it that the tool is on.

```cpp
constexpr ToolPath(const Curve& curve, const Side& side);
```

- `length();`: Returns the length of the curve.

```cpp
constexpr T length() const;
```

- `operator()(s);`: Returns the tool's end and its direction at the distance `s` along the curve, held at the curve's ends. Where the side is along the curve, the direction is 0.

```cpp
constexpr kinematics::ToolAim<T> operator()(T s) const;
```

## trajectory::AxisState

Holds an online axis's velocity and acceleration.

| Field | Type | Meaning |
| --- | --- | --- |
| `velocity` | `T` | Velocity [LU/s]. |
| `acceleration` | `T` | Acceleration [LU/s²]. |

## trajectory::AxisGains

Sets how a `JerkLimitedAxis` goes to its target.

A distance e from the target asks for the acceleration ωc·e, so inside the limits the axis follows as a first-order lag of time constant 1/ωc, with ωc its bandwidth.

| Field | Type | Meaning |
| --- | --- | --- |
| `bandwidth` | `T` | Bandwidth ωc at which the axis follows its target [rad/s], > 0. |
| `min_deceleration` | `T` | Least deceleration toward a target of 0 [LU/s²], ≥ 0: a stop ends sooner than the lag's tail. 0, or left out, leaves the tail. |

- `valid();`: Returns true when bandwidth is positive, `min_deceleration` is not negative, and both are finite.

```cpp
constexpr bool valid() const;
```

- `as<U>();`: Converts the gains to another scalar type.

```cpp
template<typename U>
constexpr AxisGains<damp::remove_const_t<U>> as() const;
```

## Functions

- `trajectory::eval_jet<N>(profile, t);`: Returns a planned move's position and its first N − 1 derivatives at time t, as `profile.eval_jet<N>(t)` does, for a template.

```cpp
template<size_t N, typename Profile, typename T>
constexpr auto eval_jet(const Profile& profile, T t);
```
