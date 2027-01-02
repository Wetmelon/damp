# Arm geometry

Solves the kinematics of a serial arm of any number of joints: `design::serial_arm`, `SerialArm`. Designs a SCARA from its link lengths, as a chain for `SerialArm`: `design::scara_arm`. Solves the planar five-bar linkage, or parallel SCARA: `design::five_bar`, `FiveBar`. Solves the kinematics of a Stewart platform, or hexapod: `design::stewart`, `design::stewart_symmetric`, `StewartPlatform`.

Header <damp/kinematics/serial_arm.hpp>, Header <damp/kinematics/scara.hpp>, Header <damp/kinematics/five_bar.hpp>, Header <damp/kinematics/stewart.hpp>, Category Robot kinematics

## Overview

An arm is a `DHChain`, a table of standard Denavit–Hartenberg parameters with a row per joint, each revolute or prismatic. `design::serial_arm` takes your table, `design::arm_spherical_wrist` builds a six-axis arm's from its link lengths, and `design::scara_arm` (scara.hpp) a SCARA's. `SerialArm` then gives the tool's pose, the Jacobian, and a numerical inverse.

The transform of joint i is Rot_z(θ)·Trans_z(d)·Trans_x(a)·Rot_x(α), with θ = q + `theta_offset` on a revolute joint, and q added to d on a prismatic one.

An arm of fewer than six joints cannot hold a whole pose: `TaskAxes` picks the coordinates its inverse controls. An arm of more than six, such as one on a rail, has a choice of solutions: a Posture says which one it takes. The limits on speed and acceleration are the trajectories', not the arm's.

The free functions recover joint angles from the links' orientations. To estimate them from IMUs, use serial_arm_pose.hpp.

A SCARA has a shoulder and an elbow about vertical axes, a vertical slide, and a wrist (RRPR). `SerialArm` runs it like any other arm; solve its inverse for the position and the yaw, `TaskAxes::position_yaw()`. The parallel SCARA, driven by two motors on its base, is the linkage of five_bar.hpp.

Two motors on the base each drive a link, and the two links beyond them meet at the end-effector, which moves in a plane. Both maps are in closed form, and each has branches to pick from: `FiveBarElbows` and Assembly.

Six legs of variable length hold a platform at any pose, as in driving simulators and pointing stages. The lengths at a pose are in closed form, so a trajectory of poses becomes six setpoints per tick. The pose at given lengths is not, and is solved by iteration.

## kinematics::DHJoint

Describes one joint by its standard (distal) DH parameters and limits.

Revolute by default; set `type` to `JointType::prismatic` for a sliding joint (then the joint variable extends `d` instead of `θ`, and `[lower, upper]` are stroke limits rather than angle limits). Mixing the two builds, e.g., a SCARA (RRPR) — see kinematics/scara.hpp. A joint with `lower == upper` is locked there.

| Field | Type | Meaning |
| --- | --- | --- |
| `a` | `T` | Link length a, along x. |
| `alpha` | `T` | Link twist α, about x [rad]. |
| `d` | `T` | Link offset d, along z. |
| `theta_offset` | `T` | Added to the angle of a revolute joint [rad]. |
| `lower` | `T` | Lower limit, an angle [rad] or a stroke. |
| `upper` | `T` | Upper limit, an angle [rad] or a stroke. |
| `type` | `JointType` | Whether it turns or slides. |

- `valid();`: Returns true when all parameters are finite and upper ≥ lower.

```cpp
constexpr bool valid() const;
```

- `continuous();`: Returns true for a revolute joint whose range is exactly one turn (the default), which turns on through ±π.

```cpp
constexpr bool continuous() const;
```

- `hold(q);`: Returns q in the joint's range: wrapped into it where the joint is `continuous()`, clamped to it otherwise.

```cpp
constexpr T hold(T q) const;
```

- `as<U>();`: Converts to another scalar type.

```cpp
template<typename U>
constexpr DHJoint<U> as() const;
```

## kinematics::DHChain

Describes an arm by its N joints and the links between them, base first, in Denavit–Hartenberg parameters.

| Field | Type | Meaning |
| --- | --- | --- |
| `joints` | `damp::array<DHJoint<T>, N>` | The joints, base first. |

- `valid();`: Returns true when every joint in the chain is valid.

```cpp
constexpr bool valid() const;
```

- `reach();`: Returns the chain's length scale, Σ |aᵢ| + |dᵢ|, plus the largest stroke of each prismatic joint.

```cpp
constexpr T reach() const;
```

- `as<U>();`: Converts to another scalar type.

```cpp
template<typename U>
constexpr DHChain<N, U> as() const;
```

## kinematics::SphericalWristGeometry

Describes the links of a 6R elbow arm with a spherical wrist, for `design::arm_spherical_wrist`.

| Field | Type | Meaning |
| --- | --- | --- |
| `base_height` | `T` | Height of the shoulder above the base (d₁). |
| `upper_arm` | `T` | Shoulder to elbow (a₂), > 0. |
| `forearm` | `T` | Elbow to wrist (d₄), > 0. |
| `tool` | `T` | Wrist to tool flange along the approach axis (d₆). |
| `joint_limit` | `T` | Every joint's limit, ± [rad]. |

## kinematics::TaskAxes

Selects which of the target pose's six coordinates an inverse controls: the position, and the rotation about each axis.

All six by default. An arm with fewer joints takes the ones it can hold: `position()` for three, `position_yaw()` for a SCARA.

| Field | Type | Meaning |
| --- | --- | --- |
| `x` | `bool` | Position along x. |
| `y` | `bool` | Position along y. |
| `z` | `bool` | Position along z. |
| `rx` | `bool` | Rotation about x. |
| `ry` | `bool` | Rotation about y. |
| `rz` | `bool` | Rotation about z (yaw). |

- `all();`: Returns all six coordinates.

```cpp
static constexpr TaskAxes all();
```

- `position();`: Returns the position alone.

```cpp
static constexpr TaskAxes position();
```

- `position_yaw();`: Returns the position and the yaw about z.

```cpp
static constexpr TaskAxes position_yaw();
```

## kinematics::IKSpec

Sets how `SerialArm::inverse` iterates.

| Field | Type | Meaning |
| --- | --- | --- |
| `iterations` | `size_t` | The most steps it takes. |
| `damping` | `T` | λ, ≥ 0: larger is slower, and holds closer to a singularity. |
| `tolerance` | `T` | Residual that ends it, ≥ 0: 0 takes 64·ε·max(1, reach), T's precision at the arm's scale (`DHChain::reach`; radians count as 1). |

## kinematics::ArmFollower

Solves an arm's inverse kinematics along a path, each point from the last answer, for `design::cartesian_move` and `design::topp`.

`SerialArm::follow` makes one. It takes each point of the path as a Pose or as a `ToolAim`, and stays on the branch that it starts on. The angle of a joint whose range is one whole turn goes on through ±π, where `SerialArm::inverse` steps back by a turn: past there it is outside the joint's limits by whole turns, as a commanded angle that goes on has to be.

A planner asks for the points in their order, and back again, so that it is never far from the last answer.

- `ArmFollower(arm, start);`: Constructs it from the arm, which it copies, and the joint values to start from.

```cpp
constexpr ArmFollower(const SerialArm<N, T>& arm, const damp::array<T, N>& start);
```

- `ArmFollower(arm, start, posture);`: Constructs it from the arm, the joint values to start from, and the posture that its spare joints stay near.

```cpp
constexpr ArmFollower(const SerialArm<N, T>& arm,
                      const damp::array<T, N>& start,
                      const Posture<N, T>& posture);
```

- `operator()(target);`: Returns the joint values for the next point, a Pose or a `ToolAim`. A point that is not solved leaves the last answer where it was.

```cpp
template<typename Target>
constexpr JointSolution<N, T> operator()(const Target& target) const;
```

- `operator()(target, posture);`: Returns the joint values for the next point near a posture of its own, which may move along the path.

```cpp
template<typename Target>
constexpr JointSolution<N, T> operator()(const Target& target, const Posture<N, T>& posture) const;
```

It is for a joint that should travel evenly while the others follow the path's shape, such as a heavy rail under a light arm:

```cpp
struct Station { kinematics::ToolAim<double> aim; double rail; };
const auto stations = [&](double s) { return Station{.aim = bead(s), .rail = s / bead.length() * 3.0 - 1.5}; };
const auto joints_at = [ik = arm.follow(q_now)](const Station& at) { return ik(at.aim, {.joints = {at.rail, 0.0, 0.6, …}, .weights = kWeights}); };
const auto move = design::topp<256>(stations, joints_at, bead.length(), kJoints);
```

- `last();`: Returns the last answer: the joint values at the last point solved, or those it started from.

```cpp
constexpr const damp::array<T, N>& last() const;
```

## kinematics::SCARAGeometry

Describes the links of a series SCARA, for `design::scara_arm`.

| Field | Type | Meaning |
| --- | --- | --- |
| `link1` | `T` | Shoulder link length (a₁), > 0. |
| `link2` | `T` | Elbow link length (a₂), > 0. |
| `base_height` | `T` | Height of the arm's plane above the base (d₁). |
| `z_stroke` | `T` | Travel of the vertical axis, > 0: it raises the tool from `base_height`. |
| `tool` | `T` | Fixed tool offset along +z (d₄). |
| `joint_limit` | `T` | The revolute joints' limit, ± [rad]. |

## kinematics::FiveBarGeometry

Describes a symmetric five-bar linkage: its links, the spacing of its two motors, and their limits.

The motors are on the x axis, at ±`base_separation`/2, and the end-effector works above them (y > 0) by default.

| Field | Type | Meaning |
| --- | --- | --- |
| `base_separation` | `T` | Distance between the two motors' axes, > 0. |
| `proximal` | `T` | Length of the links the motors drive, > 0. |
| `distal` | `T` | Length of the links that meet at the end-effector, > 0. |
| `limits` | `Bounds<2, T>` | The motors' angles {left, right}, from +x [rad] (default none). |

- `valid();`: Returns true when all three lengths are finite and positive and the limits are a box.

```cpp
constexpr bool valid() const;
```

- `as<U>();`: Converts to another scalar type.

```cpp
template<typename U>
constexpr FiveBarGeometry<U> as() const;
```

## kinematics::FiveBarElbows

Selects the branch of a five-bar's inverse, each arm's elbow, both outwards by default.

| Field | Type | Meaning |
| --- | --- | --- |
| `left` | `Elbow` | The left arm's. |
| `right` | `Elbow` | The right arm's. |

## kinematics::StewartGeometry

Describes a Stewart platform: its six base anchors, its six platform anchors, its home height, and the legs' limits.

Leg i joins `base[i]` to `platform[i]`. Home is the platform level at `home_height` above the base.

| Field | Type | Meaning |
| --- | --- | --- |
| `base` | `damp::array<Vec3<T>, kStewartLegs>` | The legs' lower anchors, in the base's frame. |
| `platform` | `damp::array<Vec3<T>, kStewartLegs>` | The legs' upper anchors, in the platform's frame. |
| `limits` | `Bounds<1, T>` | A leg's shortest and longest length, ≥ 0 (required). |
| `home_height` | `T` | Height of the platform's origin above the base's at home. |

- `valid();`: Returns true when the geometry is finite, the limits run from 0 up with some travel, and no two anchors coincide.

```cpp
constexpr bool valid() const;
```

- `as<U>();`: Converts to another scalar type.

```cpp
template<typename U>
constexpr StewartGeometry<U> as() const;
```

## kinematics::PlatformMotion

Holds where a platform is and how it moves: its pose, its velocity, and its acceleration, as a motion simulator commands them.

Every vector is in the base's axes, and the linear ones are the platform's origin's.

| Field | Type | Meaning |
| --- | --- | --- |
| `pose` | `Pose<T>` | Where it is. |
| `velocity` | `Vec3<T>` | Its origin's [LU/s]. |
| `angular_velocity` | `Vec3<T>` | [rad/s]. |
| `acceleration` | `Vec3<T>` | Its origin's [LU/s²], without gravity. |
| `angular_acceleration` | `Vec3<T>` | [rad/s²]. |

- `as<U>();`: Converts to another scalar type.

```cpp
template<typename U>
constexpr PlatformMotion<U> as() const;
```

## kinematics::SymmetricStewartGeometry

Describes the common symmetric hexagonal rig, for `design::stewart_symmetric`.

Six base anchors on one circle and six platform anchors on another, each in three pairs 120° apart whose two anchors straddle the pair's direction by ± the half-angle.

| Field | Type | Meaning |
| --- | --- | --- |
| `base_radius` | `T` | Base anchor circle's radius, > 0. |
| `platform_radius` | `T` | Platform anchor circle's radius, > 0. |
| `base_half_angle` | `T` | Half the angle between the anchors of a base pair [rad]. |
| `platform_half_angle` | `T` | Half the angle between the anchors of a platform pair [rad]. |
| `home_height` | `T` | Height of the platform's origin above the base's at home. |
| `limits` | `Bounds<1, T>` | A leg's shortest and longest length, ≥ 0 (required). |

## kinematics::JointType

Selects whether a joint turns or slides.

| Value | Meaning |
| --- | --- |
| `revolute` | Turns about the joint's z axis: q adds to θ. |
| `prismatic` | Slides along the joint's z axis: q adds to d. |

## kinematics::Elbow

Selects which way an arm's elbow bends, seen with the end-effector above the motors (y > 0).

| Value | Meaning |
| --- | --- |
| `out` | Away from the other arm. |
| `in` | Towards the other arm. |

## kinematics::Assembly

Selects the branch of a five-bar's forward map: on which side of its elbows the end-effector is, seen with the left elbow on the left.

| Value | Meaning |
| --- | --- |
| `up` | Above the line through the elbows. |
| `down` | Below it. |

## Functions

- `kinematics::mount(DHChain<N, T> on, DHChain<M, T> arm);`: Mounts an arm on the end of another chain, such as a second robot on the first one's flange.

```cpp
template<size_t N, size_t M, typename T>
constexpr DHChain<N + M, T> mount(const DHChain<N, T>& on, const DHChain<M, T>& arm);
```

The result is one arm of all their joints, those of `on` first, with its base and its tool those of the two ends.

| Argument | Meaning |
| --- | --- |
| `on` | The chain that carries the arm. The arm's base frame is its last frame. |
| `arm` | The arm that it carries. |

Returns: The chain of both, for `design::serial_arm`.

- `kinematics::mount(DHJoint<T> on, DHChain<M, T> arm);`: Mounts an arm on one more joint: a rail that carries it, or a turntable.

```cpp
template<size_t M, typename T>
constexpr DHChain<M + 1, T> mount(const DHJoint<T>& on, const DHChain<M, T>& arm);
```

A joint slides or turns along the z axis of the frame before it, so an arm on a rail has a base frame whose z axis is along the rail, and targets are given in that frame. An `alpha` of −π/2 then stands the arm up on the frame's y axis:

```cpp
// A six-axis arm on a 4 m rail: seven joints
constexpr kinematics::DHJoint kRail{.alpha = -damp::numbers::pi_v<double> / 2, .lower = -2.0, .upper = 2.0, .type = kinematics::JointType::prismatic};
constexpr kinematics::SerialArm arm{design::serial_arm(kinematics::mount(kRail, kSixAxis.chain))};
```

| Argument | Meaning |
| --- | --- |
| `on` | The joint that carries the arm. |
| `arm` | The arm that it carries. |

Returns: The chain of both, for `design::serial_arm`.

- `kinematics::select_nearest(chain, solutions, count, reference);`: Picks, of several joint sets that reach one target, the one nearest a reference.

```cpp
template<size_t M, size_t N, typename T>
constexpr size_t select_nearest(const DHChain<N, T>& chain,
                                const damp::array<damp::array<T, N>, M>& solutions,
                                size_t count,
                                const damp::array<T, N>& reference);
```

For an arm whose inverse you have in closed form, with its several branches: the index, among the first `count` sets, of the least sum of squared joint differences to `reference`, so a path stays on one branch. A revolute joint's difference is wrapped to [−π, π); a prismatic joint's is its stroke's, as it is. Returns `count` (an invalid index) when `count == 0`.

| Argument | Meaning |
| --- | --- |
| `chain` | The arm, for its joints' types. |
| `solutions` | The joint sets. |
| `count` | How many of them are filled. |
| `reference` | The joint values to stay near, such as the last ones. |

- `kinematics::revolute_angle_about_axis(q_parent, q_child, joint_axis_parent);`: Returns the signed angle of a revolute joint about a known axis, from the orientations of its two links.

```cpp
template<typename T = double>
constexpr T revolute_angle_about_axis(const Quaternion<T>& q_parent,
                                      const Quaternion<T>& q_child,
                                      const Vec3<T>& joint_axis_parent);
```

Relative rotation of the child in the parent body frame: $q_{\mathrm{rel}} = q_{\mathrm{parent}}^{-1} \otimes q_{\mathrm{child}}$. The rotation vector is projected onto `joint_axis_parent`. Pure motion about that axis recovers the joint angle; residual components (free strapdown drift) are discarded — the open-loop form of a revolute joint constraint.

| Argument | Meaning |
| --- | --- |
| `q_parent` | parent link orientation (body → world). |
| `q_child` | child link orientation (body → world). |
| `joint_axis_parent` | unit joint axis in the parent body frame. |

Returns: signed angle [rad] in [−π, π).

- `kinematics::joint_angles_from_frame_orientations(chain, frame_q);`: Returns the revolute joint angles from the orientations of the DH frames {0,…,N}.

```cpp
template<size_t N, typename T = double>
constexpr damp::array<T, N> joint_angles_from_frame_orientations(
    const DHChain<N, T>& chain,
    const damp::array<Quaternion<T>, N + 1>& frame_q);
```

`frame_q`[k] is the body→world orientation of frame $\{k\}$ (after joints $0\ldots k-1$). Between frames the standard-DH rotation is $R_z(q_j + \theta_{\mathrm{off},j})\,R_x(\alpha_j)$: the twist $R_x(\alpha_j)$ is removed from the relative rotation of `frame_q`[j+1] w.r.t. `frame_q`[j], the angle about z is taken from what remains (its twist about z, so drift about other axes is discarded), and $\theta_{\mathrm{off},j}$ is subtracted, giving the joint variable `SerialArm::forward` takes. Prismatic joints are left at `0` (supply stroke from a length sensor separately).

| Argument | Meaning |
| --- | --- |
| `chain` | geometry (joint types). |
| `frame_q` | orientations of frames 0…N. |

- `kinematics::frame_orientations(arm, q);`: Returns the orientations of the DH frames {0,…,N} at the given joint values.

```cpp
template<size_t N, typename T = double>
constexpr damp::array<Quaternion<T>, N + 1> frame_orientations(
    const SerialArm<N, T>& arm,
    const damp::array<T, N>& q);
```

They are what ideal orientation sensors on the links would read, for a simulation.

- `kinematics::is_spherical_wrist(chain, tol);`: Returns true when a 6R chain has a spherical wrist, the last three joints revolute with axes that meet in a point (Pieper).

```cpp
template<size_t N, typename T>
constexpr bool is_spherical_wrist(const DHChain<N, T>& chain, T tol = T{0});
```

| Argument | Meaning |
| --- | --- |
| `chain` | The arm's geometry. |
| `tol` | Length taken as zero; 0 (default) takes 64·ε of the chain's reach. |

## Constants

| Constant | Meaning |
| --- | --- |
| `kinematics::kStewartLegs` | Gives the number of legs of a Gough–Stewart platform. |

## Other names

| Name | What it is |
| --- | --- |
| `kinematics::SerialArm6` | Names a `SerialArm` with six joints, a 6R industrial arm. |
