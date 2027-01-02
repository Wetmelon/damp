# Six-axis arm: a weld round two pipes

A six-axis arm welds a branch onto a standing pipe. The seam where two round pipes meet is not flat, and the torch has to lean out of its corner all the way round, so five of the joints move at once. The sixth would only turn the torch about itself, and stands still. Numbers match [`six_axis_arm_controller.hpp`](six_axis_arm_controller.hpp).

The SIL writes `plots/motion/six_axis_arm_3d.html`, a 3D animation of the whole job, with the weld colored by how far the torch was off the seam.

## The seam

The weld is described as one would say it: this curve, with the torch perpendicular to it, on this side.

```cpp
trajectory::ToolPath{seam, side}
```

`seam` is the corner between the pipes. The pipe has the radius $`P = 0.12`$ m (`kPipe`) and its branch $`B = 0.08`$ m (`kBranch`). At an angle $`\varphi`$ round the branch, from its top, the corner is at

```math
p(\varphi) = p_0 + \begin{bmatrix} -\sqrt{P^2 - B^2\sin^2\varphi} \\ B\sin\varphi \\ B\cos\varphi \end{bmatrix}
```

`side` is where the torch comes from: off the pipe's wall, leaning 0.4 rad (`kLean`) away from the branch's. Both walls' normals are perpendicular to the corner, and so this torch would be without help. For another side, such as straight up, `ToolPath` takes out the share along the seam.

`ToolPath` measures the seam, so the torch goes along it at the speed asked for, however `seam` runs from 0 to 1. It leaves the torch's turn about itself to the arm.

`kArm<>.follow(kHome)` finds the joints, each point's from the last, and the first point's from home. That keeps the whole seam on one branch of the arm's solutions, with the elbow up as at home. On this seam the wrist stays 0.59 rad or more from straight, where two of its joints would turn against each other. The lean decides that. At 0.7 rad the wrist comes within 0.16 rad of straight and has to turn so fast that the weld takes 14.3 s, and at 0.8 rad the plan is refused.

## The moves

| Move | Design | What it keeps |
| ---- | ------ | ------------- |
| To the seam, and home | `design::trajectory` between two sets of angles | Each joint's speed, acceleration, and jerk. The joints start and arrive together, wherever that takes the torch. |
| The weld | `design::cartesian_move` | The torch on the seam at 40 mm/s, as an S-curve, and each joint's limits |
| The scan | `design::topp` | The torch on the seam in the least time that the joints' limits allow |

The seam is 520 mm long. The weld takes 13.3 s, and the same lap as a scan 1.6 s. Both are planned on 128 points, and the tick reads the joints from the plan without solving for them.

## The torques

`torques` is the arm's inverse dynamics by Newton and Euler: from the base out, how each link accelerates, and then the moments of all that about each joint. Each link is a mass with one inertia about its center, and each motor's rotor adds its own through the gear. The firmware uses it twice:

- on each tick, for the torques that the planned motion needs, gravity among them;
- at start-up, for the arm's inertia where the seam starts (`inertia`), a column for each joint. It is the law's model.

## The law

One LQG corrects all six joints. Its state is how far each joint is off its plan, and the rate of that:

```math
M\,\ddot e = \tau_{law} + d
```

- $`M`$ is the arm's whole inertia matrix where the seam starts, so the law knows that a torque on the shoulder also moves the elbow. It changes as the arm moves: at the base it goes from 25 % less at home to 49 % more along the seam, at the shoulder by 12 % at most, and at the other joints by 10 % at most. One $`M`$ serves for all of it, as the model's torques do most of the work.
- $`d`$ is an `InputDisturbance` on each joint: the friction, a heavier torch, and the change of $`M`$ over the job. The filter estimates it from the encoders, and the law cancels it.
- The law may add 30 % of each motor's torque. The model's torques take up to 37 % in the scan.

## At start-up

The moves and the law are designed in `begin()` and not by the compiler: the inverse kinematics iterates at 255 points of the seam, and the law has 18 states, which is more than the compilers' default limits allow. The designs then are in the firmware, 280 kB of flash on a Cortex-M7 with g++ 14 at `-O2`, and what they return is in 22 kB of RAM. When one fails, `begin()` returns false, and the sketch leaves the arm on its brakes.

## What the SIL checks

It integrates the arm's whole dynamics, with $`M(q)`$ and the torques of its speeds at each step. The torch is 1 kg heavier than the model, the forearm 10 %, and the upper arm 5 %, and each joint has up to 6 N·m of friction. The torch is compared with the seam itself, and not with the plan's joints.

- The torch stays within 0.1 mm of the seam in the weld, and within 0.2 mm in the scan.
- Both laps keep each joint's limits, and the scan has a joint within a tenth of a limit for more than 90 % of the time.
- No motor is asked for more torque than it has.

The joints are stiff here. A gear that winds up needs a model with the motor and the link apart, as the belts of [`../corexy/`](../corexy/) have.
