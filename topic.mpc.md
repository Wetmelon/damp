# MPC

Model-predictive control and the QP solvers it runs on, continuous and mixed-integer.

A model-predictive controller (MPC) plans the input over the next `NP` steps, the prediction horizon, with `NC` free moves `Δu`, the control horizon. Each tick it solves that plan as a quadratic program (QP), applies the first move, and plans again on the next tick. The limits are part of the plan: hard on `u` (`ActuatorLimits`) and on its moves (`ActuatorRateLimits`), soft by default on outputs and states (`OutputLimits`, `StateLimits`), so a limit too tight bends the plan instead of leaving the QP without a solution. While no limit is active the law is linear, and the design checks that loop's poles.

A design starts with `suggest_mpc_horizon`, which gives `NP` and `NC` from the settling time you want, or from a stable plant's own. `design::mpc<NP, NC>` takes the plant (discrete, or continuous with `kTs`), an `MPCCost`, and the options, which pick the kind of law. On the measured state it ticks `step(y_ref, x)`. Through a filter (`KalmanNoise`, `ObserverPoles`, or `ObserverGain`) it takes the readings, `step(y_ref, y)`. With a filter and a disturbance model (`InputDisturbance`, `OutputDisturbance`, …) it holds `y_ref` without offset under a constant load and model error: offset-free MPC. `TrackedOutputs` says which outputs `y_ref` holds; without it or a disturbance model the law is a regulator, `step(x)`. The result deploys as `MPC`, or `Law<kRes, float>` for a `constexpr` design.

The weights are in the signals' own units. The design scales the QP's inputs and outputs by their limits' ranges inside, so the units do not change how well it is conditioned. The horizon ends with the DARE terminal cost by default (`DareCost`), which costs the tick nothing. `InvariantSet` adds hard terminal rows that keep the loop stable and the QP feasible under its limits, and `TerminalCost` is MATLAB®'s plain finite horizon. `maximal_invariant_set` computes such a set for a loop of your own.

The QP has `NC·NU` moves, one slack more with soft limits, and two-sided rows for each limit over the horizon. The law solves it with a `WarmStartActiveSetSolver`, which starts from the last tick's active set, and `QPIterations` caps its iterations, so a tick has a worst-case time. `MPC law{res, AdmmSolver{}}` names another solver, and the runtime's page says which to pick. The same solvers run once on a QP of your own: `design::solve_qp` (exact, by the Goldfarb–Idnani active set), `solve_qp_admm` (OSQP's ADMM, also for a linear program), `solve_qp_interior_point`, and `solve_miqp` for mixed-integer variables. The examples `heater_mpc` (a dead time and a disturbance model) and `reaction_wheel` run an MPC in a SIL.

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

## Runtimes

| Runtime | What it does |
| --- | --- |
| `MPC` | Runs a model-predictive controller on the measured state, or on an estimator's estimate of it. |

## Blocks

| Block | What it does |
| --- | --- |
| MPC shape | Names the sizes of an MPC and the parts it holds, as one value: `MPC<MpcShape{.nx = 2, .nu = 1, .ny = 1, .np = 10, .nc = 4, .nz = 1}, float>`. |

## QP solvers

| Page | What it does |
| --- | --- |
| `solve_qp` | Solves a small, dense quadratic program exactly, to the rounding of its scalar type, by the dual active-set method of Goldfarb and Idnani. |
| `solve_qp_admm` | Solves a convex quadratic program to a set tolerance by ADMM, the operator splitting of OSQP, also where its Hessian is only positive semidefinite. |
| `solve_qp_interior_point` | Solves a quadratic program by a primal-dual interior-point method, in about the same number of steps however many constraints bind, typically 10 to 30. |
| `solve_miqp` | Solves a mixed-integer quadratic program (MIQP), in which the variables you mark must be integers, by branch and bound. |
| `WarmStartActiveSetSolver` | Solves a tick's QP by the active set, starting from the last tick's: the default of `MPC` and `MHE`. |
| `ActiveSetSolver` | Solves a tick's QP by the active set from the beginning, and keeps nothing between ticks. |
| `AdmmSolver` | Solves a tick's QP by ADMM, the operator splitting of OSQP, to a set tolerance, starting from the last tick's solution. |
| `InteriorPointSolver` | Solves a tick's QP by an interior-point method, in about as many steps however many limits bind. |
| QP results and bounds | Holds what a QP is given and answers with: its status, its results, its two-sided rows, and the bound of a row without a limit. |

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
| `DareCost` | Ends an MPC's horizon with the cost-to-go of its own Δu stage cost, from a DARE (the default). |
| `InvariantSet` | Ends an MPC's horizon with the DARE terminal cost, and keeps the last state in that cost's maximal invariant set with up to `NT_max` hard rows. |
| `TerminalCost` | Ends an MPC's horizon with a plain output weight on the last step, and no cost past it. |

## Specs

| Spec | What it does |
| --- | --- |
| `MPCCost` | Weights an MPC's output error, its moves, and each input's distance from its target, and sets the penalty on the soft limits' slack. |
| `AdmmSettings` | Sets the penalty, the tolerances, and the relaxation of an ADMM solve. |

These are the ones only designs of Control take. The rest are under options and specs.
