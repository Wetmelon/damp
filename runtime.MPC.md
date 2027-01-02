# MPC

Runs a model-predictive controller on the measured state, or on an estimator's estimate of it.

Header <damp/controllers/mpc.hpp>, Category Model predictive control

## Description

One type runs every design of `design::mpc`. Each tick solves the design's QP for the planned moves and applies the first. `MPC law{res.as<float>()}` deduces the law from the result, and `Law<kRes, float>` names it for a struct member.

```cpp
// A double integrator, its state x = [position, speed] measured: the position held at y_ref
constexpr StateSpace plant{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr double kTs = 0.1; // [s]
constexpr auto kRes = design::mpc<15, 5>(
    plant, kTs, design::MPCCost{},
    design::ActuatorLimits{.lower = -0.5, .upper = 0.5},
    design::TrackedOutputs{});

static constinit MPC law{kRes.as<float>()};

// each tick, the position wanted y_ref and the state x read, both in float:
const float u = law.step(y_ref, x); // inside [−0.5, 0.5]
```

#### What it reads

- With no estimator, `update(m)` takes the plant's state x. With an `InputDelay`, the law holds the delay states itself.

- With an estimator (a `KalmanNoise`, `ObserverPoles`, or an `ObserverGain`), it takes the plant's outputs y. The member `estimator` is the `FixedGainObserver` that estimates the state, which `state_estimate()` reads.

- With an estimator and a disturbance model, the estimator is on `[x; d]`, and the law holds `y_ref` without offset. `disturbance_estimate()` reads d̂.

What a design does not have is not there to call: the function does not compile.

#### Tick order

`step()` is one tick: `predict()`, then `update(m)`, then `control()`, which solves the QP. To write the command as soon as it is computed, call the parts yourself: `update(m)`, `control(…)`, write the command, `back_calculate(u_sat)` where a stage after the law clamps it, then `predict()`. `predict()` takes the input applied as the base of the next move, and moves the estimator and the delay states with it.

#### Arguments

The arguments go in one order: `y_ref`, then a planned trajectory `x_ref, u_ref`, then the measured disturbance `d`, then the measurement `m`. `control()` takes the ones before `m`. They are the forms of `StateFeedback`.

With one input (`NU = 1`) the command is a number of type `T`, as on a SISO law, and so is what `last_command()` and `input_target()` return. `u`, `u_ref`, `u_sat`, and `u_ff` take a number too. With more inputs the command is a `ColVec<NU, T>`. The law names these types: `Command` is the command, `State` is `x_ref`, a `ColVec` of the plant's states (`ModelState` with the delay states of an `InputDelay` after them), and `Measurement` is `m`, the plant's state on a law that measures it, else the readings `y` of its estimator.

The declarations under Object functions name the types and sizes of the forms: `Command` is the command, `T` or `ColVec<NU, T>`; `R` is `y_ref`, a `Reference` or a `Preview`; `X` is `x_ref`, a `State` or a `ModelState`; `D` is the measured disturbance `d`, a `ColVec<NM, T>` or a `MeasuredPreview`; `NM` is that of the measured disturbance `d`; and `NIn` is that of the measurement `m`, the state on the measured state or the outputs through a filter (`NYM`).

#### Reference

With `TrackedOutputs` or a disturbance model, the law takes `y_ref` and holds those outputs at it. `y_ref` is one value per output, held over the horizon, or a `Preview`: the reference at each of the `NP` steps ahead. The last one is held after the horizon: the terminal cost, and the rows of an `InvariantSet`, are about its steady state. Without a list of outputs or a disturbance model, the law is a regulator and takes no `y_ref`.

`x_ref` and `u_ref` feed a planned trajectory forward. Beside `y_ref` they are a difference, which adds to the target's steady state. On a regulator they are the trajectory itself. The plan carries `x_ref` forward on the model, so it follows without lag a trajectory that the model follows. The limits on outputs and states stay on the plant's own values.

With an `InputDelay`, an `x_ref` of the plant's states takes `u_ref` as each delay state's reference, which is exact at a steady state. An `x_ref` of the whole model gives each delay state its own, so the law follows a moving trajectory exactly: the plant's states, then the inputs of the last N ticks, `[x; v(k−1); …; v(k−N)]`, as `StateFeedforward` takes them and `OutputInverse` returns them. The plan's own move, `u_ref` less `v(k−1)`, is then known, and `Rdu` weighs what the command moves beyond it.

With a `MeasuredDisturbance`, each tick takes d, holds it over the horizon, and gives it to the estimator at the next `predict()`. With a `DisturbancePreview` among the design's options, a tick also takes a `MeasuredPreview` in place of d: an array of `NP` values, where entry k acts from sample k to sample k + 1, and entry 0 is the d of a tick without one. The last value is held after the horizon, and the estimator takes entry 0.

The two previews start one sample apart: `Preview` entry 0 is `y_ref` at sample 1, the first output a move reaches, and `MeasuredPreview` entry 0 is d from sample 0, now. From one timeline with the present at n, entry k of the first is r(n + k + 1), and of the second d(n + k). On a continuous plant, whose cost is integrated over each period, entry k of both covers period k.

#### Input target

`Ru` pulls each input toward the input that holds `y_ref`. `set_input_target(u)` sets another target, such as a preferred valve opening or the cheaper of two actuators. `Ru` then trades it against the outputs, so a target off the input that holds `y_ref` leaves an offset. `clear_input_target()` returns to the default.

#### Limits

The limits are the design's, and `set_limits()` changes them at run time. The ones on `u` and `Δu` are hard, and the command is clamped into them whatever the solver returns. The ones on outputs and states are soft by default. The ones on combinations (a `CoupledLimits`) are hard on inputs and moves and soft with an output. A limit on d̂ (a `DisturbanceLimits`) is not in the QP: `update()` clamps the estimate into it.

`set_limits()` takes the options that the design takes, one or more of `ActuatorLimits`, `ActuatorRateLimits`, `OutputLimits`, `StateLimits`, `CoupledLimits`, and `DisturbanceLimits`. The kinds left out stay as they are, and an end left out of an option is unbounded. A getter for each kind returns the option in force. To move one end, read the option, change it, and set it:

```cpp
auto lim = law.actuator_limits();
lim.upper[0] = 0.4f; // a weaker supply
if (!law.set_limits(lim)) {
    // refused, and nothing changed: the table below says when
}
```

The rows of the QP are the design's, and `set_limits()` moves their ends alone. The list of an `OutputLimits` or a `StateLimits`, the matrices of a `CoupledLimits`, and the softness of each stay as designed: the getter returns them with the ends, and `set_limits()` refuses an option with others. An option written anew therefore repeats the design's softness where that is not the default.

#### Operating point

A design on a linearization, or with an `OperatingPoint` option, runs in absolute units: the state or the readings, `y_ref`, the command, the limits, and the input target are the plant's own.

#### Handing over

While another source drives the plant (an operator, another law), call `track(u, …)` in place of `step(…)`: the same arguments, after the input applied u. An estimator predicts with u, so d̂ learns the load that the other source holds against. The next move then starts from u, so `Rdu` and an `ActuatorRateLimits` shape the moves away from it. `track()` solves no QP.

#### A reading that is not finite

The law does not test its arguments: check readings, references, and reported inputs for NaN and ±Inf before the tick (`damp::isfinite`). A filter does test its own reading. One it refuses costs the law that reading alone: the filter predicts, the command comes from the prediction, and `last_status()` is `UpdateStatus::refused` until the next reading it takes.

#### A design that failed

A failed design does not compile when it is constant-evaluated. At run time it leaves `valid()` false: `control()` holds the last input applied, and `last_qp_status()` is `Refused`.

#### Solver

The law solves its QP with a `WarmStartActiveSetSolver`, which starts from the last tick's active set, and `Law<kRes, T>` always does. `MPC law{res, ADMMSolver{}}` names another, without a size:

| Solver | Pick it when |
| --- | --- |
| `WarmStartActiveSetSolver` | by default: exact, and cheapest where the active limits change little from tick to tick |
| `ActiveSetSolver` | a tick must keep nothing from the one before it, for example to check the default |
| `ADMMSolver` | every iteration must cost the same, and an answer to a set tolerance is accurate enough |
| `InteriorPointSolver` | many limits bind at once, or a tick that runs out of iterations must still come close to feasible |
| `PiecewiseAffineLaw` | a small problem must run with no iterations: `design::explicit_mpc` solves the QP offline, and `MPC law{ex}` looks up its command |

With any of the others the law also holds both sides of every limit as rows of their own.

A design with an `IntegerInputs` searches its integer plans with its own solver, and does not compile with another. A tick starts from the factor of H, and keeps nothing else from the last one.

The QP has `NZ1` variables, the `NC·NU` moves and one slack where there are output, state, or coupled limits, and `NI1` two-sided rows: one for each input and move limit over the `NC` moves, one for each listed output or state at each step of the horizon, one for each coupled limit at each move, or at each step where it reads an output, and the terminal set's. An iteration of the active set costs about `NZ1²` multiply-adds for its solves and `NI1·NZ1` to find a violated row, and `QPIterations` caps the iterations: the budget sets a tick's worst case.

A solve that runs out of iterations, or finds no solution, still gives a command, and `last_qp_status()` reports it. With soft output and state limits, the default, the law applies the last iterate: the plan under the limits it had taken in when it stopped. With a hard output or state limit (a softness of 0), a hard `CoupledLimits`, or an `InvariantSet`, it applies that plan only when it meets every row, and otherwise holds the input applied last. An input held past a hard coupled limit moves onto it, as far as the limits on `Δu` allow in a tick. Either way the command is inside the limits on `u` and `Δu`.

A solver of your own is a type with the call `solver(H, f, A, b, max_iterations)` that returns a `QPResult`. The law gives it the rows $A x \le b$ as one-sided rows: the upper side of each limit, then the lower side of each. It forms `A` once, when it is built, and only `f` and `b` change from tick to tick. A solver that keeps state sized on the QP puts the class that holds it in a member template `On<NV, NI, T>`, as `ADMMSolver` does: the law sizes it, and `qp_solver()` reaches it.

## Designs

| Design | What it does |
| --- | --- |
| `explicit_mpc` | Solves an MPC ahead of time over a range of states and references, so that each tick looks up its gains in place of solving a QP. |
| `mpc` | Designs a model-predictive controller (MPC), which plans the moves `Δu` each tick by solving a quadratic program (QP) within the limits on the plant. |

## Construction

- `MPC();`: Constructs a law with no design: `valid()` is false until a design is assigned.

```cpp
constexpr MPC();
```

- `MPC(result, solver);`: Runs a design of `design::mpc` in the runtime's scalar, `MPC law{res.as<float>()};`.

```cpp
template<typename Observer>
constexpr MPC(const design::MPCResult<Core::Artifacts, Observer, Core::TargetResult>& result,
              const Solver& solver = Solver{});
```

A failed design does not compile when it is constant-evaluated.

| Argument | Meaning |
| --- | --- |
| `result` | The design, with its estimator and its limits. |
| `solver` | The QP's solver, to name another than the default or to give one its settings. |

- `MPC(result);`: Runs an explicit MPC (`design::explicit_mpc`): the design's law, its piecewise-affine table in the QP solver's place, `MPC law{ex};`.

```cpp
template<typename Observer, typename Regions>
constexpr MPC(const design::ExplicitMPCResult<design::MPCResult<Core::Artifacts, Observer, Core::TargetResult>, Regions>& result);
```

A failed explicit design leaves the law invalid, and does not compile when it is constant-evaluated. A table that does not fit the law's room leaves it no region, and every tick holds its input (`QPStatus::Refused`).

## Object functions

| Member | What it is | Present |
| --- | --- | --- |
| `update(m)` | The measurement update: holds the state x, or corrects the estimate with the outputs y. | Always. |
| `update(m, gate)` | The same with one reading behind an `InnovationGate` of its own, in place of the design's. | An `InnovationGate`. |
| `control(…)``step(…)` | The command u; one whole tick, which takes the measurement m last. | In the forms below. |
| `control()``step(m)` | The regulator. | No `y_ref` and no measured d. |
| `control(x_ref, u_ref)``step(x_ref, u_ref, m)` | The regulator about a planned trajectory, absolute about an operating point. | No `y_ref` and no measured d. |
| `control(y_ref)``step(y_ref, m)` | The law holding `y_ref`, held or a `Preview`. | Outputs held at `y_ref` (`NZ > 0`). |
| `control(y_ref, x_ref, u_ref)``step(y_ref, x_ref, u_ref, m)` | The same about a planned trajectory, a difference from the target's steady state. | Outputs held at `y_ref`. |
| `control([y_ref,] [x_ref, u_ref,] d)``step([y_ref,] [x_ref, u_ref,] d, m)` | Each form under the measured disturbance d. | A `MeasuredDisturbance` (`NM > 0`), in place of the forms without d. |
| `d in any form` | Its value now, held over the horizon, or a `MeasuredPreview`: its value at each of the `NP` periods. | A preview with a `DisturbancePreview` among the design's options. |
| `x_ref in any form` | The plant's states, or the whole model's: the plant's, then the delay states. | The whole model's with an `InputDelay`. |
| `track(u, …)` | In place of each `step` while another source drives the plant: its arguments, after the input applied u. | Beside each `step`. |
| `predict()` | The time update with the input applied, which becomes the base of the next move. | Always. |
| `back_calculate(u_sat, u_ff)` | Records the input the plant received, where a stage after the law clamped the command or added the feedforward `u_ff`. The next move starts from it, or on an input of an `IntegerInputs` from the integer nearest it. | Always. |
| `last_command()` | The command of the last `control()` or `step()`, or the input the last `track()` handed over from; after a `back_calculate`, the input it reported, which the next `predict()` uses. | Always. |
| `saturated()` | Whether the last command is at an end of its `ActuatorLimits`, or its move at an end of its `ActuatorRateLimits`. | Always. |
| `actuator_limits()` | The limits on `u` in force, as the design's option. On an input of an `IntegerInputs`, they are the integers inside those given. | Always. |
| `actuator_rate_limits()``output_limits()``state_limits()``coupled_limits()` | The limits of each other kind in force, as the design's option with its list, its rows, and its softness. | The option among the design's. |
| `disturbance_limits()` | The limits on d̂ in force. | A disturbance model. |
| `set_gains(res)` | Installs another design of the same options, for a plant that changed (adaptive MPC). The limits in force, the last command, and the estimate stay. | A design held in members (`::Tunable`, `::Dense`), and no explicit MPC. |
| `set_limits(opts...)` | Changes the limits given, and keeps the others. Refused as a whole (false, nothing changed) for an end that is NaN or ±Inf or a lower end above its upper one, for another list, matrix, or softness than the design's, for limits that leave an input of an `IntegerInputs` no integer or no whole step a tick, for a hard row of a `CoupledLimits` on inputs alone that no input inside their limits meets (each row alone), and with an `InvariantSet` for a limit on `u`, `Δu`, outputs, or states other than the one in force. A kind the design left out does not compile, but on `::Dense` those on `u` and d̂ do. | Always. |
| `sample_time()` | The sample time of the design. | Always. |
| `operating_point()` | The plant's point the law runs about: .x, .u and .y. | A design about a point. |
| `set_operating_point(op)` | Moves that point and keeps the absolute limits and the memory. Refused for an entry that is not finite, and with an `InvariantSet`. | A design about a point, except on a `Law<kRes, T>` with an estimator. |
| `set_input_target(u)` | Sets the input `Ru` pulls toward, held or one per move. Refused for an entry that is not finite. | Always. |
| `input_target()``input_target_preview()` | The input target of the first move; of each of the `NC` moves, over its hold with a `HoldSteps`. | Always. |
| `clear_input_target()` | Undoes `set_input_target`: `Ru` pulls toward the target's input again. | Always. |
| `state_estimate()` | The estimate of the model's state, with the delay states of an `InputDelay` after the plant's. | An estimator. |
| `disturbance_estimate()` | The estimate d̂ of the disturbance. | A disturbance model. |
| `estimator` | The `FixedGainObserver` that estimates the state. Retune it with `estimator.set_gains(M)`, restart it with `estimator.reset(x0)`. | An estimator; an empty `NoEstimator` otherwise. |
| `qp_solver()` | The solver, with its warm start. `qp_solver().reset()` drops that. An explicit MPC's is its `PiecewiseAffineLaw`, read only. | Except on the `Law` of a design with no limits, which solves no QP, and with an `IntegerInputs`. |
| `last_qp_status()` | How the last solve ended (`QPStatus`): `Success`; `MaxIterations`, the budget ran out; `Infeasible`; `Degenerate` or `NonFinite`, the numbers broke down; or `Refused`, a law with no design. | Always. |
| `last_status()` | What the filter did with the last reading (`UpdateStatus`): `ok`, `refused` where it was not finite, or `rejected` by an `InnovationGate`. | An estimator. |
| `last_iterations()` | The iterations of the last solve: with an `IntegerInputs`, the relaxations or the nodes of its search. | Always. |
| `last_cost()` | The QP's objective at the last solve. | Always. |
| `last_slack()` | How far the last solve relaxed the soft limits, 0 for not at all. | Always. |
| `reset()` | Returns the input applied to 0, or to the operating point's u, clears what the last solve reported, and returns the estimate to its start: the design's `InitialEstimate`, else 0 or the operating point, d̂ to 0. `estimator.reset(x0)` restarts the estimate elsewhere. | Always. |
| `valid()` | Whether the law has a design it runs. | Always. |

- `update(m);`: Takes the measurement `m`: the plant's state, or its outputs with an estimator.

```cpp
constexpr void update(const ColVec<NYM, T>& m);
```

- `update(m, gate);`: Takes the reading `m` behind the gate `gate`, in place of the design's `InnovationGate`, on a design that took one.

```cpp
constexpr void update(const ColVec<NYM, T>& m, const design::InnovationGate<T>& gate);
```

- `control();`: Returns the regulator's command at the last update: x* = 0, u* = 0 (about an operating point, at it).

```cpp
constexpr Command control();
```

- `control(y_ref);`: Returns the command that holds `y_ref`, at the last update.

```cpp
template<typename R = Reference>
constexpr Command control(const R& y_ref);
```

- `control(x_ref, u_ref);`: Returns the regulator's command about a planned trajectory (x*, u*), in x's and u's own units: absolute about an operating point.

```cpp
template<typename X = State>
constexpr Command control(const X& x_ref, const ColVec<NU, T>& u_ref);
```

- `control(y_ref, d);`: Returns the command that holds `y_ref` under the measured disturbance `d`.

```cpp
template<typename R = Reference, typename D = Disturbance>
constexpr Command control(const R& y_ref, const D& d);
```

- `control(y_ref, x_ref, u_ref);`: Returns the command of control(`y_ref`) about a planned trajectory (x*, u*), which adds to the target's steady state: a difference from it.

```cpp
template<typename R = Reference, typename X = State>
constexpr Command control(const R& y_ref, const X& x_ref, const ColVec<NU, T>& u_ref);
```

- `control(x_ref, u_ref, d);`: Returns the command of control(`d`) about a planned trajectory (x*, u*), to which the steady state's move under d adds.

```cpp
template<typename X = State, typename D = Disturbance>
constexpr Command control(const X& x_ref, const ColVec<NU, T>& u_ref, const D& d);
```

- `control(y_ref, x_ref, u_ref, d);`: Returns the command of control(`y_ref`, `d`) about a planned trajectory (x*, u*): the reference and its feedforward come first, then the measured disturbance.

```cpp
template<typename R = Reference, typename X = State, typename D = Disturbance>
constexpr Command control(const R& y_ref, const X& x_ref, const ColVec<NU, T>& u_ref, const D& d);
```

- `step(m);`: Runs one tick: `predict()`, update(`m`), then `control()`.

```cpp
constexpr Command step(const Measurement& m);
```

- `step(y_ref, m);`: Runs one tick: `predict()`, update(`m`), then control(`y_ref`). The basic call.

```cpp
template<typename R = Reference>
constexpr Command step(const R& y_ref, const Measurement& m);
```

- `step(x_ref, u_ref, m);`: Runs one tick: `predict()`, update(`m`), then control(`x_ref`, `u_ref`).

```cpp
template<typename X = State>
constexpr Command step(const X& x_ref, const ColVec<NU, T>& u_ref, const Measurement& m);
```

- `step(y_ref, d, m);`: Runs one tick: `predict()`, update(`m`), then control(`y_ref`, `d`).

```cpp
template<typename R = Reference, typename D = Disturbance>
constexpr Command step(const R& y_ref, const D& d, const Measurement& m);
```

- `step(y_ref, x_ref, u_ref, m);`: Runs one tick: `predict()`, update(`m`), then control(`y_ref`, `x_ref`, `u_ref`).

```cpp
template<typename R = Reference, typename X = State>
constexpr Command step(const R& y_ref,
                       const X& x_ref,
                       const ColVec<NU, T>& u_ref,
                       const Measurement& m);
```

- `step(x_ref, u_ref, d, m);`: Runs one tick: `predict()`, update(`m`), then control(`x_ref`, `u_ref`, `d`).

```cpp
template<typename X = State, typename D = Disturbance>
constexpr Command step(const X& x_ref,
                       const ColVec<NU, T>& u_ref,
                       const D& d,
                       const Measurement& m);
```

- `step(y_ref, x_ref, u_ref, d, m);`: Runs one tick: `predict()`, update(`m`), then control(`y_ref`, `x_ref`, `u_ref`, `d`).

```cpp
template<typename R = Reference, typename X = State, typename D = Disturbance>
constexpr Command step(const R& y_ref,
                       const X& x_ref,
                       const ColVec<NU, T>& u_ref,
                       const D& d,
                       const Measurement& m);
```

- `track(u, m);`: Takes the place of step(m) while another source drives the plant: runs its `predict()` and update(m), then sets the memory from `u`, the input applied: the next command starts from it on a law with integrators or a `design::Handover`, and on an MPC.

```cpp
constexpr void track(const ColVec<NU, T>& u, const Measurement& m);
```

- `track(u, y_ref, m);`: Takes the place of step(`y_ref`, m) while another source drives the plant: runs its `predict()` and update(m), then sets the memory from `u`, the input applied: the next command starts from it on a law with integrators or a `design::Handover`, and on an MPC.

```cpp
template<typename R = Reference>
constexpr void track(const ColVec<NU, T>& u, const R& y_ref, const Measurement& m);
```

- `track(u, x_ref, u_ref, m);`: Takes the place of step(`x_ref`, `u_ref`, m) while another source drives the plant: runs its `predict()` and update(m), then sets the memory from `u`, the input applied: the next command starts from it on a law with integrators or a `design::Handover`, and on an MPC.

```cpp
template<typename X = State>
constexpr void track(const ColVec<NU, T>& u,
                     const X& x_ref,
                     const ColVec<NU, T>& u_ref,
                     const Measurement& m);
```

- `track(u, y_ref, d, m);`: Takes the place of step(`y_ref`, d, m) while another source drives the plant: runs its `predict()` and update(m), then sets the memory from `u`, the input applied: the next command starts from it on a law with integrators or a `design::Handover`, and on an MPC.

```cpp
template<typename R = Reference, typename D = Disturbance>
constexpr void track(const ColVec<NU, T>& u, const R& y_ref, const D& d, const Measurement& m);
```

- `track(u, y_ref, x_ref, u_ref, m);`: Takes the place of step(`y_ref`, `x_ref`, `u_ref`, m) while another source drives the plant: runs its `predict()` and update(m), then sets the memory from `u`, the input applied: the next command starts from it on a law with integrators or a `design::Handover`, and on an MPC.

```cpp
template<typename R = Reference, typename X = State>
constexpr void track(const ColVec<NU, T>& u,
                     const R& y_ref,
                     const X& x_ref,
                     const ColVec<NU, T>& u_ref,
                     const Measurement& m);
```

- `track(u, x_ref, u_ref, d, m);`: Takes the place of step(`x_ref`, `u_ref`, d, m) while another source drives the plant: runs its `predict()` and update(m), then sets the memory from `u`, the input applied: the next command starts from it on a law with integrators or a `design::Handover`, and on an MPC.

```cpp
template<typename X = State, typename D = Disturbance>
constexpr void track(const ColVec<NU, T>& u,
                     const X& x_ref,
                     const ColVec<NU, T>& u_ref,
                     const D& d,
                     const Measurement& m);
```

- `track(u, y_ref, x_ref, u_ref, d, m);`: Takes the place of step(`y_ref`, `x_ref`, `u_ref`, d, m) while another source drives the plant: runs its `predict()` and update(m), then sets the memory from `u`, the input applied: the next command starts from it on a law with integrators or a `design::Handover`, and on an MPC.

```cpp
template<typename R = Reference, typename X = State, typename D = Disturbance>
constexpr void track(const ColVec<NU, T>& u,
                     const R& y_ref,
                     const X& x_ref,
                     const ColVec<NU, T>& u_ref,
                     const D& d,
                     const Measurement& m);
```

- `set_gains(result);`: Installs another design of `design::mpc` with the same options, in any scalar: adaptive MPC, on a plant linearized or identified again at run time.

```cpp
template<typename QP, typename Observer, typename Target>
    requires(Core::template takes_redesign<QP>)
constexpr bool set_gains(const design::MPCResult<QP, Observer, Target>& result);
```

The design is the next model's, made by the call that designed the law in the first place. It brings the QP, the weights and the softness in it, the filter's model and gain, and the operating point. The limits in force (`set_limits`), the last command, which the next move starts from, and the estimate stay, as on every law's `set_gains(res)`. With a disturbance model that is right where the plant changed with the model. Where the last model was wrong, d̂ holds what it left out, and the filter takes that back over its own settling time. A law that is not `valid()` starts on the design, its limits included.

`Law<kRes, T>`, whose QP is a constant of the type, has no `set_gains`: use its `::Tunable` or its `::Dense`. An explicit MPC has none, as its regions were solved for one model.

`design::adaptive` makes the redesign for you, from the plant: `law.set_plant(plant)`.

A design about an operating point takes one at rest. To linearize a plant along its motion, at a point that is not, design about no point, and give the constant that the linearization leaves, $f(x_0, u_0) - A x_0 - B u_0$, as the `.Bd` of a `MeasuredDisturbance` that each tick takes as 1.

The design runs on the device, and much of its time goes into its own checks. Estimates for a Cortex-M4F at `-O2` in `float`, from an emulator, with a `TerminalCost`, a limit on u, and one on its moves:

| Design | Model | Executed | Flash | Stack |
| --- | --- | --- | --- | --- |
| on the measured state | 2 states, 10 steps, 3 moves | 0.10 million instructions | 49 kB | 4.6 kB |
| on the measured state | 4 states, 20 steps, 4 moves | 0.42 million | 44 kB | 9.3 kB |
| a Kalman filter and a disturbance model | 2 states, 10 steps, 3 moves | 0.20 million | 109 kB | 6.2 kB |
| a Kalman filter and a disturbance model | 4 states, 20 steps, 4 moves | 0.82 million | 110 kB | 13 kB |

That is 1 to 9 ms at 168 MHz, where a tick of these laws takes about 0.1 ms or less. Where it does not fit in a period, design in a background task, and hand the result to the tick.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `result` | The design, from `design::mpc`. |

Returns: True when it is in force. False, with nothing changed, for a failed design, one for another `sample_time()` than a running law's, one that lists other outputs, states, or integer inputs, or limits other combinations (a `CoupledLimits`' rows), and one with an `InvariantSet` built for other limits than those in force.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `S` | The sizes and parts (`MPCShape`): the plant's states, inputs, and outputs, the horizons, the outputs held at `y_ref`, the disturbances, the input delay states, the limits' counts, the terminal set's room, and `Holds::point` about an operating point. |
| `T` | Scalar type. |
| `Estimator` | The estimator: a `FixedGainObserver`, or `NoEstimator` on the measured state. |
| `Solver` | QP solver, named without a size. |
| `Store` | Where the design's data live: members (void), or on `Law<kRes, T>` constants of the type. |

## Compare with MATLAB®

Compare with MATLAB®'s `mpcmove(mpcobj, xc, ym, r, v)`.
