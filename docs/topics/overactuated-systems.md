An overactuated machine has more actuators than motions to control: fourteen motors under a stage that moves in six axes, or a six-axis arm on a rail, which makes seven joints for a tool with six coordinates. Many commands then do the same job, and the controller has to choose one. The choice is the same in each case: the one that costs the least, by weights of yours, inside every actuator's limits.

| What is spare | What to use |
| --- | --- |
| Motors that push one body, such as a wafer stage, a multirotor, or a vehicle with a motor on each wheel | A law for the body's axes, and after it a small QP that shares the force it asks for among the motors (control allocation), as in the example below |
| Actuators of a linear plant that differ in speed or in range, such as a coarse and a fine one | One LQ law ([`design::state_feedback`](design.state_feedback.html)) or one MPC ([`design::mpc`](design.mpc.html)) with all of them as inputs |
| Joints of an arm, such as a rail under it, a seventh axis, or a second robot that carries it | A [`Posture`](block.arm-posture.html) in the inverse kinematics of its [`SerialArm`](runtime.SerialArm.html) |
| The tool's turn about itself, such as a nozzle's or a mill's, on an arm of six joints | The same, with a `ToolAim` as the target |

To share a force, write down what each motor does to the body, a column of a matrix `B` for each, and solve on each tick for the motors' forces `u` that give the force `w` that the law asks for. The example minimizes `|u|² + ρ·|B·u − w|²` with a large `ρ`, inside each motor's limits. While the motors can give `w`, they do, to a part in some thousands, and with the least effort. Where they cannot, they give the nearest force. A weight for each axis in that second term says which axis gives way first, and a motor that has failed is one with limits of 0. `B` is constant here, so [`WarmStartActiveSetSolver`](runtime.WarmStartActiveSetSolver.html) keeps its factor from tick to tick. Where `B` changes with the position, call its `reset()` before the solve. Tell the law what the motors gave, `back_calculate(B·u)`, so that its integrators hold while they are at their limits.

An LQ law or an MPC on all the inputs needs no such step: the cost on each input, `R` of an `LQRCost` or `Ru` of an `MPCCost`, says how much of the work it takes. It knows each actuator's dynamics, where the QP above takes every motor as instant. The LQ law clamps each input on its own, and the MPC plans the others around the one at its limit.

An arm with spare joints takes a `Posture`: the joint values to stay near, and each joint's weight. Of all the joints that put the tool at its target, `arm.inverse(target, q_now, posture)` returns the nearest to the posture, and where a joint reaches its limit, the others take over. For a path, give `arm.follow(q_now, posture)` to [`design::topp`](design.topp.html) or [`design::cartesian_move`](design.cartesian_move.html). Without a posture the spare joints drift as the tool moves, and the planners refuse a path on which the way back does not give the joints of the way out.

Describe the machine as one chain of joints from a frame that stands still with the part to the tool, and put it together with [`mount`](block.arm-geometry.html):

| Machine | The chain |
| --- | --- |
| An arm on a rail | `mount(rail, arm)`, with the rail a sliding joint |
| An arm beside a table that turns the part, as for 3D printing | `mount(table, arm)`, seen from the part: the table is the first joint, turned the other way, and the path is the part's own |
| A robot that carries a robot | `mount(large, small)` |

A heavy rail under a light arm should travel evenly, while the arm follows the path's shape. Give the follower a posture for each point, whose rail moves along with the path. The [rail example](https://github.com/Wetmelon/damp/tree/main/examples/motion/arm_on_rail) lays a wavy bead of glue this way: the arm holds 360 mm/s, where a rail that follows the tool has to speed up and brake on each wave, and brings it down to 236 mm/s.

The weights choose which joints move, and not how fast the tool can go: the planners take the joints that the inverse gives them and find the time. Nothing here knows an arm's masses, so a limit on a joint's torque has to be given as one on its acceleration.
