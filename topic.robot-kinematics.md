# Robot kinematics

Forward and inverse kinematics of robot arms, SCARAs, deltas, gantries, and Stewart platforms, and an arm's joint angles from an IMU on each link.

## Overview

Kinematics maps the joints of a machine to its tool, and back. Each machine is a design that checks its geometry, and a runtime that solves it: a geometry that cannot work is refused at compile time, not on the machine.

A serial arm of any number of joints is a table of Denavit–Hartenberg parameters: `design::serial_arm` takes your table, `design::arm_spherical_wrist` builds a six-axis arm's, and `design::scara_arm` a SCARA's. `SerialArm` then gives the tool's pose, the Jacobian, and a numerical inverse, which starts from a seed that picks the branch. It takes a `Pose`, or a `ToolAim`, a point and the way the tool points, for a tool that is the same all round. The parallel machines have closed forms: `FiveBar`, `RotaryDelta`, and `LinearDelta`, and so do gantries, `CoreXY`, and polar machines. `StewartPlatform` has a closed-form inverse and an iterative forward solve. Given the platform's motion, its inverse also gives each leg's speed and acceleration, for a motion simulator such as the flight simulator example. An arm with more joints than its task needs, such as one on a rail, takes a `Posture` that says where the spare ones belong: Overactuated systems shows it.

An inverse returns its values with a status, and tests false when the point is out of reach or outside the joints' limits. Test it before you command the joints.

`design::serial_arm_pose` estimates an arm's joints from an IMU on each link, for a machine without joint encoders such as an excavator. The gyros carry the estimate between readings, and an encoder, a length sensor, or a position reading corrects its drift. With a `LinkLevels` the same IMUs' accelerometers correct it too, each as a level, and only a joint about the vertical still needs a sensor of its own. The excavator example runs this way.

These headers are outside `control.hpp`: include the one you use, or `damp/motion_pack.hpp`. To plan a tool's move through an arm's inverse, see Trajectories.

## Example

```cpp
// #include "damp/motion_pack.hpp" beside control.hpp
// A SCARA from its link lengths [m]: a checked chain of four joints
constexpr auto kScara = design::scara_arm(SCARAGeometry{.link1 = 0.4, .link2 = 0.3, .base_height = 0.2, .z_stroke = 0.15});
static_assert(kScara.success);

const SerialArm<4, float> arm{kScara.as<float>()};

// The joints that put the tool at a point with a fixed yaw, from a seed that picks the elbow's side
const damp::array<float, 4> kSeed{0.3f, 1.2f, 0.07f, -1.5f};

auto joints_at(const Vec3<float>& p) {
    return arm.inverse({.orientation = Quaternion<float>::identity(), .translation = Translation3<float>(p)}, kSeed, TaskAxes::position_yaw());
}

// A straight line of the tool in the least time the joints allow: the inverse runs here, and never on the tick
constexpr design::JointLimits kJoints{.velocity = {2.0f, 2.0f, 0.3f, 4.0f}, .acceleration = {10.0f, 10.0f, 2.0f, 20.0f}};

auto plan_line(const Vec3<float>& from, const Vec3<float>& to) {
    const LinearPath<float> path{from, to};
    return Trajectory{design::topp<64>(path, joints_at, path.length(), kJoints)};
}

// The same arm without encoders: its joints from an IMU on each link, corrected by a length sensor and a marker
constexpr auto kPose = design::serial_arm_pose(
    kScara.chain, design::ArmPoseNoise{.angle_walk = 0.02, .length_walk = 0.05, .initial_length_std = 0.1, .length_std = 0.001, .position_std = 0.005}
);
constinit SerialArmPoseFilter pose{kPose.as<float>()};

void tick(const damp::array<IMUSample<float>, 5>& imus, float stroke, float dt) {
    pose.step(imus, dt);
    pose.update_joint(2, stroke);
}
```

## Designs

| Design | What it does |
| --- | --- |
| `serial_arm` | Designs a serial arm of any number of joints, revolute or prismatic, from a row of Denavit–Hartenberg parameters and limits for each. |
| `arm_spherical_wrist` | Designs a six-axis elbow arm with a spherical wrist from its link lengths, as a chain for `SerialArm` to run. |
| `scara_arm` | Designs a series SCARA (RRPR) from its link lengths, as a chain of four joints for `SerialArm` to run. |
| `five_bar` | Designs a five-bar linkage from its link lengths, checked to have points that both arms reach. |
| `rotary_delta` | Designs a rotary delta, three arms driven by servos, checked to have points that all three reach. |
| `linear_delta` | Designs a linear delta, three rods on vertical carriages, checked to have points that all three reach. |
| `stewart` | Designs a Stewart platform (a hexapod) from its twelve anchors, checked to stand at its home pose. |
| `stewart_symmetric` | Designs a Stewart platform of the common symmetric hexagonal kind, its anchors placed from two radii and two half-angles. |
| `serial_arm_pose` | Designs a filter that estimates an arm's joints from an inertial sensor on each link, for a machine without joint encoders, such as an excavator. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `SerialArm` | Solves the forward and inverse kinematics and the Jacobian of a serial arm of N joints. |
| `FiveBar` | Maps a five-bar linkage's two motor angles to its end-effector, and back. |
| `RotaryDelta` | Maps a rotary delta's three servo angles to its platform's position, and back. |
| `LinearDelta` | Maps a linear delta's three carriage heights to its platform's position, and back. |
| `CartesianMap` | Maps a gantry's actuators to its axes, each by a gain and an offset of its own. |
| `CoreXY` | Maps the two motors of a `CoreXY` belt machine to its head's x and y. |
| `PolarMap` | Maps a polar machine's radius and angle to its tool's x and y, and back. |
| `StewartPlatform` | Maps a Stewart platform's pose to its six leg lengths, and back. |
| `SerialArmPoseFilter` | Runs an arm's pose filter: joint values from the relative gyro rates of the links, corrected by the readings the arm has. |

## Blocks

| Block | What it does |
| --- | --- |
| Poses and solutions | Defines `Pose`, a rigid body's position and orientation, which the kinematics share. Defines what a kinematic solve returns: its values, and whether they answer it. |
| Arm geometry | Solves the kinematics of a serial arm of any number of joints: `design::serial_arm`, `SerialArm`. Designs a SCARA from its link lengths, as a chain for `SerialArm`: `design::scara_arm`. Solves the planar five-bar linkage, or parallel SCARA: `design::five_bar`, `FiveBar`. Solves the kinematics of a Stewart platform, or hexapod: `design::stewart`, `design::stewart_symmetric`, `StewartPlatform`. |
| Delta geometry | Solves the two delta robots: `RotaryDelta`, driven by three servos, and `LinearDelta`, by three carriages. |
| Arm readings and simulated IMUs | Estimates a serial arm's joints from an IMU on each link, with an optional attitude filter on one link and sparse encoder, length, and position readings. |

## Options

| Option | What it does |
| --- | --- |
| `LinkAttitude` | Runs an attitude filter on one link's IMU, for an arm whose base tilts or turns. |
| `LinkLevels` | Keeps an arm's joints from drifting by the accelerometer of each link's IMU, with no other sensor. |
| `IMUMounts` | Gives each IMU's orientation in its link's DH frame, for IMUs that are not aligned with it. |

## Specs

| Spec | What it does |
| --- | --- |
| `DHChain` | Describes an arm by its N joints and the links between them, base first, in Denavit–Hartenberg parameters. |
| `SphericalWristGeometry` | Describes the links of a 6R elbow arm with a spherical wrist, for `design::arm_spherical_wrist`. |
| `SCARAGeometry` | Describes the links of a series SCARA, for `design::scara_arm`. |
| `FiveBarGeometry` | Describes a symmetric five-bar linkage: its links, the spacing of its two motors, and their limits. |
| `RotaryDeltaGeometry` | Describes a rotary delta: its two platforms, its arms, its rods, and the servos' limits. |
| `LinearDeltaGeometry` | Describes a linear delta: its towers, its platform, its rods, and the carriages' limits. |
| `StewartGeometry` | Describes a Stewart platform: its six base anchors, its six platform anchors, its home height, and the legs' limits. |
| `SymmetricStewartGeometry` | Describes the common symmetric hexagonal rig, for `design::stewart_symmetric`. |
| `ArmPoseNoise` | Sets how far an arm's joints move between readings, how well their start is known, and the noise of their readings. |

Its designs take others too, which several topics share: they are under options and specs.
