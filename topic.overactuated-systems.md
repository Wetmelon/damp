# Overactuated systems

Machines with more actuators than motions to control: share a force among motors inside their limits, and place the spare joints of an arm on a rail or beside a rotating bed.

## Overview

An overactuated machine has more actuators than motions to control: fourteen motors under a stage that moves in six axes, or a six-axis arm on a rail, which makes seven joints for a tool with six coordinates. Many commands then do the same job, and the controller has to choose one. The choice is the same in each case: the one that costs the least, by weights of yours, inside every actuator's limits.

| What is spare | What to use |
| --- | --- |
| Motors that push one body, such as a wafer stage, a multirotor, or a vehicle with a motor on each wheel | A law for the body's axes, and after it a `control_allocation`, which shares the force it asks for among the motors, as in the example below |
| Actuators of a linear plant that differ in speed or in range, such as a coarse and a fine one | One LQ law (`design::state_feedback`) or one MPC (`design::mpc`) with all of them as inputs |
| Joints of an arm, such as a rail under it, a seventh axis, or a second robot that carries it | A `Posture` in the inverse kinematics of its `SerialArm` |
| The tool's turn about itself, such as a nozzle's or a mill's, on an arm of six joints | The same, with a `ToolAim` as the target |

To share a force, write down what each motor does to the body, a column of a matrix for each, and give it with the motors' ranges to `design::control_allocation`. On each tick it takes the force that the law asks for and returns a command for each motor. While the motors can give the force, they do, and with the least effort. Where they cannot, they give the nearest force, and an `AllocationCost` says which axis gives way first. Tell the law what the motors gave, `law.back_calculate(share.achieved())`, so that its integrators hold while the motors are at their limits. A motor that has failed is one with limits of 0. Where the matrix changes with the position, design again for the new position and install it with `set_gains`.

An LQ law or an MPC on all the inputs needs no such step: the cost on each input, `R` of an `LQRCost` or `Ru` of an `MPCCost`, says how much of the work it takes. It knows each actuator's dynamics, where a control allocation takes every motor as instant. The LQ law clamps each input on its own, and the MPC plans the others around the one at its limit.

An arm with spare joints takes a `Posture`: the joint values to stay near, and each joint's weight. Of all the joints that put the tool at its target, `arm.inverse(target, q_now, posture)` returns the nearest to the posture, and where a joint reaches its limit, the others take over. For a path, give `arm.follow(q_now, posture)` to `design::topp` or `design::cartesian_move`. Without a posture the spare joints drift as the tool moves, and the planners refuse a path on which the way back does not give the joints of the way out.

Describe the machine as one chain of joints from a frame that stands still with the part to the tool, and put it together with `mount`:

| Machine | The chain |
| --- | --- |
| An arm on a rail | `mount(rail, arm)`, with the rail a sliding joint |
| An arm beside a table that turns the part, as for 3D printing | `mount(table, arm)`, seen from the part: the table is the first joint, turned the other way, and the path is the part's own |
| A robot that carries a robot | `mount(large, small)` |

A heavy rail under a light arm should travel evenly, while the arm follows the path's shape. Give the follower a posture for each point, whose rail moves along with the path. The rail example lays a wavy bead of glue this way: the arm holds 360 mm/s, where a rail that follows the tool has to speed up and brake on each wave, and brings it down to 236 mm/s.

The weights choose which joints move, and not how fast the tool can go: the planners take the joints that the inverse gives them and find the time. Nothing here knows an arm's masses, so a limit on a joint's torque has to be given as one on its acceleration.

## Example

```cpp
// #include "damp/motion_pack.hpp" beside control.hpp, for the arm

// A stage on four linear motors: a column holds what 1 N from that motor does, along x, along y, and as a moment
constexpr Matrix kB{{1.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 1.0}, {-0.2, 0.2, -0.2, 0.2}};

constexpr auto kShare = design::control_allocation(kB, design::ActuatorLimits{.lower = {-20.0, -20.0, -20.0, -20.0}, .upper = {20.0, 20.0, 20.0, 20.0}});

static constinit Law<kShare, float>::Tunable share; // ::Tunable holds the limits as members, for a motor that fails

// Each tick, w from the law of the stage's three axes: the motors' forces. Then law.back_calculate(share.achieved())
ColVec<4, float> motors(const ColVec<3, float>& w) { return share.step(w); }

// A motor that is lost is one with no room: the three others take over
bool lose_motor(size_t i) {
    auto limits = share.actuator_limits();
    limits.lower[i] = 0.0f;
    limits.upper[i] = 0.0f;
    return share.set_limits(limits);
}

// A six-axis arm on a 4 m rail: seven joints, for a tool with six coordinates. The base frame's z axis is along the rail
constexpr auto    kSixAxis = design::arm_spherical_wrist(SphericalWristGeometry{.base_height = 0.5, .upper_arm = 0.6, .forearm = 0.55, .tool = 0.2});
constexpr DHJoint kRail{.alpha = -damp::numbers::pi_v<double> / 2, .lower = -2.0, .upper = 2.0, .type = JointType::prismatic};
const SerialArm   arm{design::serial_arm(mount(kRail, kSixAxis.chain))};

// Where the spare joint belongs: near this posture, with 0.3 m of the rail as bad as 1 rad of a joint
constexpr Posture kAtWork{.joints = {0.0, 0.0, 2.33, -0.03, 0.0, -0.72, 0.0}, .weights = {11.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0}};

constexpr design::JointLimits kJoints{.velocity = {1.5, 2.5, 2.5, 3.0, 5.0, 5.0, 6.0}, .acceleration = {2.0, 12.0, 12.0, 15.0, 40.0, 40.0, 60.0}};

// The tool along 2.4 m of the rail in the least time, pointing down
auto plan_line() {
    const ToolPath line{[](double u) { return Vec3<double>{0.8, 0.3, (2.4 * u) - 1.2}; }, Vec3<double>{0.0, 1.0, 0.0}};
    return Trajectory{design::topp<64>(line, arm.follow(kAtWork.joints, kAtWork), line.length(), kJoints)};
}
```

## Designs

| Design | What it does |
| --- | --- |
| `control_allocation` | Designs the step after a law on a machine with more actuators than motions to control, such as a stage on eight linear motors, a multirotor, or a vehicle with a motor on each wheel. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `ControlAllocation` | Runs a control allocation: the command for each actuator that gives the force a law asks for. |

## Blocks

| Block | What it does |
| --- | --- |
| Arm posture | Says where an arm with more joints than its task needs keeps the spare ones: `Posture`, for `SerialArm::inverse` and `SerialArm::follow`. |

## Options

| Option | What it does |
| --- | --- |
| `AllocationCost` | Weights which axis gives way first when the actuators run out, and how much of the work each actuator takes. |

Its designs take others too, which several topics share: they are under options and specs.
