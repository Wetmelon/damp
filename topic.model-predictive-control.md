# Model predictive control

MPC plans the command ahead, inside limits on inputs, outputs, and states. It solves a small optimization problem, a QP, on each tick, or looks up an answer worked out ahead of time.

## Overview

A model-predictive controller (MPC) plans the input over the next `NP` steps, the prediction horizon, with `NC` free moves `Δu`, the control horizon. Each tick it solves that plan as a quadratic program (QP), applies the first move, and plans again on the next tick. The limits are part of the plan: hard on `u` (`ActuatorLimits`) and on its moves (`ActuatorRateLimits`), soft by default on outputs and states (`OutputLimits`, `StateLimits`), so a limit too tight bends the plan instead of leaving the QP without a solution. A `CoupledLimits` limits combinations of the signals, such as a power budget that several actuators share or an octagon inside a current circle. While no limit is active the law is linear, and the design checks that loop's poles.

A design starts with `suggest_mpc_horizon`, which gives `NP` and `NC` from the settling time you want, or from a stable plant's own. `design::mpc<NP, NC>` takes the plant (discrete, or continuous with `kTs`), an `MPCCost` or an `BrysonWeights` (the largest acceptable value of each output's error, input, and move), and the options, which pick the kind of law. On the measured state it ticks `step(y_ref, x)`.

Through a filter (`KalmanNoise`, `ObserverPoles`, or `ObserverGain`) it takes the readings, `step(y_ref, y)`. With a filter and a disturbance model (`InputDisturbance`, `OutputDisturbance`, …) it holds `y_ref` without offset under a constant load and model error: offset-free MPC. `TrackedOutputs` says which outputs `y_ref` holds; without it or a disturbance model the law is a regulator, `step(x)`. The result deploys as `MPC`, or `Law<kRes, float>` for a `constexpr` design, which keeps the QP's matrices in flash and the limits that `set_limits` moves in RAM. The plan can also look ahead: `y_ref` may be a `Preview`, its value at each of the `NP` steps, and with a `DisturbancePreview` so may the measured disturbance of a `MeasuredDisturbance`, such as a road grade or a planned load.

The weights are in the signals' own units. The design scales the QP's inputs and outputs by their limits' ranges inside, so the units do not change how well it is conditioned. The horizon ends with the DARE terminal cost by default (`DARECost`), which costs the tick nothing. `InvariantSet` adds hard terminal rows that keep the loop stable and the QP feasible under its limits, and `TerminalCost` is MATLAB®'s plain finite horizon. `maximal_invariant_set` computes such a set for a loop of your own.

The QP has `NC·NU` moves, one slack more with soft limits, and two-sided rows for each limit over the horizon. The law solves it with a `WarmStartActiveSetSolver`, which starts from the last tick's active set, and `QPIterations` caps its iterations, so a tick has a worst-case time. `MPC law{res, ADMMSolver{}}` names another solver, and the runtime's page says which to pick. The time of a tick grows with the moves: `HoldSteps` holds each move for a number of periods, so that a few of them cover a long horizon (move blocking). `IntegerInputs` makes the listed inputs take integer values (a relay, a number of stages, a gear): the law then searches the integer plans each tick, within the same `QPIterations`, by a sphere decoder where every input is an integer and by branch and bound beside continuous ones. A plant that changes with its operating point takes one MPC per point: `design::schedule` builds the table, and its law switches to the nearest point's design without a jump of the command.

A small MPC in a fast loop can run without a solver. `design::explicit_mpc` solves the QP ahead of time over the range of states and references you give it, and the law then looks its command up in a table, which takes the same time on every tick (explicit MPC). The table grows quickly with the control horizon and the limits, so it suits a control horizon of 1 to 3 and a few limits, and its limits cannot change at run time.

Where the plant changes with a variable you measure, `design::schedule` switches between designs made ahead. Where it is linearized or identified again at run time (adaptive MPC), `design::adaptive` gives a law whose `set_plant(plant)` makes the design again on that plant between ticks, and keeps the limits in force, the last command, and the estimate. The design then runs on the device, and `MPC` says what it costs there.

A maneuver that no linear model covers, such as a pendulum that swings up, takes `design::nmpc<NP>`, a nonlinear MPC. It plans on the plant's equations `ẋ = f(x, u)` themselves, which it integrates and differentiates along the plan on every tick. Its cost is an LQR's, on the states and the inputs, so near its operating point the law is `design::state_feedback`'s with the same cost, until a limit is active. A tick costs more than a linear MPC's, and the plan is the best one near the last tick's, not the best of all. The example `swing_up` runs it with an extended Kalman filter on the same equations.

The same solvers run once on a QP of your own: `design::solve_qp` (exact, by the Goldfarb–Idnani active set), `solve_qp_admm` (OSQP's ADMM, also for a linear program), `solve_qp_interior_point`, and `solve_miqp` for mixed-integer variables. The examples `heater_mpc` (a dead time and a disturbance model), `reaction_wheel`, and `current_loop` (an explicit MPC at 20 kHz) run an MPC in a SIL.

## Example

```cpp
// A DC motor turning a load: x = [angle θ, speed ω], u = voltage, y = [θ, ω]
constexpr double     kTs = 0.02; // [s]
constexpr StateSpace kMotor{
    .A = Matrix{{0.0, 1.0}, {0.0, -10.0}},
    .B = Matrix{{0.0}, {20.0}},
    .C = Matrix{{1.0, 0.0}, {0.0, 1.0}},
};

// Step one: the horizons, from the settling time wanted, 0.6 s: NP = 30 steps, NC = 6 moves
constexpr auto kH = design::suggest_mpc_horizon(0.6, kTs);

// The design, on the continuous plant: weights per second, the QP on its ZOH model at kTs.
// It holds θ at y_ref, weights θ alone, keeps |u| ≤ 6 V (hard), and keeps |ω| ≤ 4 rad/s (soft).
constexpr auto kRes = design::mpc<kH.prediction_horizon, kH.control_horizon>(
    kMotor, kTs, design::MPCCost{.Qy = diag(100.0, 0.0), .Rdu = 1e-4},
    design::ActuatorLimits{.lower = {-6.0}, .upper = {6.0}},
    design::OutputLimits{.outputs = {1}, .lower = {-4.0}, .upper = {4.0}},
    design::TrackedOutputs{{0}}
);

// On the target, in float: a QP each tick, the command inside its limits.
// On a 2 rad step, u sits at 6 V for two ticks, then ω rides its 4 rad/s limit at 2 V, and θ
// settles at 2 rad once the limit lets go.
Law<kRes, float> law;

float tick(float theta_ref, float theta, float omega) {
    return law.step(theta_ref, ColVec{theta, omega}); // the state is measured: no filter
}
```

## Designs

| Design | What it does |
| --- | --- |
| `mpc` | Designs a model-predictive controller (MPC), which plans the moves `Δu` each tick by solving a quadratic program (QP) within the limits on the plant. |
| `nmpc` | Designs a model predictive controller for a plant that one linear model does not describe, such as a pendulum that swings up, a vehicle, or a quadrotor that flips. |
| `explicit_mpc` | Solves an MPC ahead of time over a range of states and references, so that each tick looks up its gains in place of solving a QP. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `MPC` | Runs a model-predictive controller on the measured state, or on an estimator's estimate of it. |
| `NMPC` | Runs a nonlinear MPC, which plans ahead on the plant's nonlinear equations on every tick. |
| `PiecewiseAffineLaw` | Runs an explicit MPC: finds the region that the state and the reference are in, and applies that region's gains, u = F·θ + g. |

## QP solvers

| Page | What it does |
| --- | --- |
| `solve_qp` | Solves a small, dense quadratic program exactly, to the rounding of its scalar type, by the dual active-set method of Goldfarb and Idnani. |
| `solve_qp_admm` | Solves a convex quadratic program to a set tolerance by ADMM, the operator splitting of OSQP, also where its Hessian is only positive semidefinite. |
| `solve_qp_interior_point` | Solves a quadratic program by a primal-dual interior-point method, in about the same number of steps however many constraints bind, typically 10 to 30. |
| `solve_miqp` | Solves a mixed-integer quadratic program (MIQP), in which the variables you mark must be integers, by branch and bound. |
| `WarmStartActiveSetSolver` | Solves an MPC's or an MHE's QP by the active-set method, starting from the last tick's answer. It is their default. |
| `ActiveSetSolver` | Solves an MPC's or an MHE's QP by the active-set method, from a cold start on every tick. |
| `ADMMSolver` | Solves a tick's QP by ADMM, the operator splitting of OSQP, to a set tolerance, starting from the last tick's solution. |
| `InteriorPointSolver` | Solves a tick's QP by an interior-point method, in about as many steps however many limits bind. |
| QP results and bounds | Defines the status and the result of a QP solve, and its constraints with a lower and an upper limit. |

## C++ types

| Page | What it does |
| --- | --- |
| MPC shape | Gives the sizes of an MPC in its C++ type, for the rare place where you write the type out yourself: `MPC<MPCShape{.nx = 2, .nu = 1, .ny = 1, .np = 10, .nc = 4, .nz = 1}, float>`. Lists the sizes that a nonlinear MPC is made of, each one named: the template argument of NMPC and of `design::NMPCResult`. |

## More functions

| Function | What it does |
| --- | --- |
| `suggest_mpc_horizon` | Suggests the prediction and control horizons, `NP` and `NC`, of a `design::mpc`. |
| `maximal_invariant_set` | Computes the largest set of states from which a closed loop keeps its limits at every later step. |

## Options

| Option | What it does |
| --- | --- |
| `ActuatorRateLimits` | Bounds how fast the command moves, its slew rate, per input, in the input's units per second. |
| `OutputLimits` | Constrains the listed plant outputs over an MPC's whole horizon, as soft constraints by default. |
| `CoupledLimits` | Constrains combinations of an MPC's inputs, moves, and outputs, such as the total of two actuators or an octagon inside a current circle. |
| `DisturbancePreview` | Lets an MPC take its measured disturbance for each period of the horizon, where you know it ahead, such as a road grade or a planned load. |
| `Require` | Refuses a design whose loop misses the margins given, with `DesignStatus::margins_not_met`. |
| `DARECost` | Ends an MPC's horizon with the cost-to-go of its own Δu stage cost, from a DARE (the default). |
| `InvariantSet` | Ends an MPC's horizon with the DARE terminal cost, and keeps the last state in that cost's maximal invariant set with up to `NT_max` hard rows. |
| `TerminalCost` | Ends an MPC's horizon with a plain output weight on the last step, and no cost past it. |
| `SlackWeight` | Prices the violation of an MPC's soft limits against the rest of its cost. |
| `HoldSteps` | Holds each planned move of an MPC for a number of periods, so that a few moves cover a long horizon. |
| `IntegerInputs` | Makes the listed inputs of an MPC take integer values: a relay, a number of stages, or a gear beside a valve or a torque. |
| `QPIterations` | Caps the QP solver's iterations per tick, an iteration limit that bounds the tick's time. |

## Specs

| Spec | What it does |
| --- | --- |
| `LQRCost` | Weights the states, the inputs, and their cross term in an LQ cost: ∫ (xᵀQx + uᵀRu + 2xᵀNu) dt, or its sum per step on a discrete plant. |
| `BrysonWeights` | Weights the cost of an LQ gain or an MPC by the largest acceptable value of each signal, by Bryson's rule. |
| `MPCCost` | Weights an MPC's output error, its moves, and each input's distance from its target. |
| `ExplicitRange` | Bounds the parameter an explicit MPC is solved over: the state, the held input, the disturbance, and the reference. |
| `ADMMSpec` | Sets the penalty, the tolerances, and the relaxation of an ADMM solve. |

Its designs take others too, which several topics share: they are under options and specs.
