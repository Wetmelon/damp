# MPC

Runs a model-predictive controller on the measured state, or on an estimator's estimate of it.

Header <damp/controllers/mpc.hpp>, Category State feedback and MPC

## Description

One type runs every design of `design::mpc`. Each tick solves the design's QP for the planned moves and applies the first. `MPC law{res.as<float>()}` deduces the law from the result, and `Law<kRes, float>` names it for a struct member.

```cpp
constexpr double kTs = 0.1;
static constexpr auto kRes = design::mpc<15, 5>(plant, kTs, design::MPCCost{}, design::ActuatorLimits{.lower = {-0.5}, .upper = {0.5}}, design::TrackedOutputs{});
static constinit MPC law{kRes.as<float>()};
// each tick:
u = law.step(y_ref, x);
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

With one input (`NU = 1`) the command is a number of type `T`, as on a SISO law, and so is what `applied()` and `input_target()` return. `u`, `u_ref`, `u_sat`, and `u_ff` take a number too. With more inputs the command is a `ColVec<NU, T>`.

#### Reference

With `TrackedOutputs` or a disturbance model, the law takes `y_ref` and holds those outputs at it. `y_ref` is one value per output, held over the horizon, or a `Preview`: the reference at each of the `NP` steps ahead. Without either, the law is a regulator and takes no `y_ref`.

`x_ref` and `u_ref` feed a planned trajectory forward. Beside `y_ref` they are a difference, which adds to the target's steady state. On a regulator they are the trajectory itself. The plan carries `x_ref` forward on the model, so it follows without lag a trajectory that the model follows. The limits on outputs and states stay on the plant's own values.

With a `MeasuredDisturbance`, each tick takes d, holds it over the horizon, and gives it to the estimator at the next `predict()`.

#### Input target

`Ru` pulls each input toward the input that holds `y_ref`. `set_input_target(u)` sets another target, such as a preferred valve opening or the cheaper of two actuators. `Ru` then trades it against the outputs, so a target off the input that holds `y_ref` leaves an offset. `clear_input_target()` returns to the default.

#### Limits

The limits are the design's, and `set_limits()` changes them at run time. The ones on `u` and `Δu` are hard, and the command is clamped into them whatever the solver returns. The ones on outputs and states are soft by default. A limit on d̂ (a `DisturbanceLimits`) is not in the QP: `update()` clamps the estimate into it.

#### Operating point

A design on a linearization, or with an `OperatingPoint` option, runs in absolute units: the state or the readings, `y_ref`, the command, the limits, and the input target are the plant's own.

#### Handing over

While another source drives the plant (an operator, another law), call `track(u, …)` in place of `step(…)`: the same arguments, after the input applied u. An estimator predicts with u, so d̂ learns the load that the other source holds against. The next move then starts from u, so `Rdu` and an `ActuatorRateLimits` shape the moves away from it. `track()` solves no QP.

#### A design that failed

A failed design does not compile when it is constant-evaluated. At run time it leaves `valid()` false: `control()` holds the last input applied, and `last_qp_status()` is `Refused`.

#### Solver

The law solves its QP with a `WarmStartActiveSetSolver`, which starts from the last tick's active set. `MPC law{res, AdmmSolver{}}` names another, without a size: `ActiveSetSolver`, `AdmmSolver`, or `InteriorPointSolver`.

## Designs

| Design | What it does |
| --- | --- |
| `mpc` | Designs a model-predictive controller (MPC), which plans the moves `Δu` each tick by solving a quadratic program (QP) within the limits on the plant. |

## Construction

- `MPC();`: Constructs a law with no design: `valid()` is false until a design is assigned.

```cpp
constexpr MPC();
```

- `MPC(result, solver);`: Runs a design of `design::mpc` in the runtime's scalar, `MPC law{res.as<float>()};`.

```cpp
template<typename Observer>
    requires(detail::mpc_estimator_traits<Estimator>::template built_from<Observer>)
constexpr MPC(const design::MPCResult<Core::Artifacts, Observer, Core::TargetResult, NID, NH, (OP ? NY : 0)>& result,
              const Solver& solver = Solver{});
```

A failed design does not compile when it is constant-evaluated.

| Argument | Meaning |
| --- | --- |
| `result` | The design, with its estimator and its limits. |
| `solver` | The QP's solver, to name another than the default or to give one its settings. |

## Object functions

| Member | What it is | Present |
| --- | --- | --- |
| `update(m)` | The measurement update: holds the state x, or corrects the estimate with the outputs y. | Always. |
| `control(…)`, `step(…)` | The command u; one whole tick, which takes the measurement m last. | In the forms below. |
| `control()`, `step(m)` | The regulator. | No `y_ref` and no measured d. |
| `control(x_ref, u_ref)`, `step(x_ref, u_ref, m)` | The regulator about a planned trajectory, absolute about an operating point. | No `y_ref` and no measured d. |
| `control(y_ref)`, `step(y_ref, m)` | The law holding `y_ref`, held or a `Preview`. | Outputs held at `y_ref` (`NH > 0`). |
| `control(y_ref, x_ref, u_ref)`, `step(y_ref, x_ref, u_ref, m)` | The same about a planned trajectory, a difference from the target's steady state. | Outputs held at `y_ref`. |
| `control([y_ref,] [x_ref, u_ref,] d)`, `step([y_ref,] [x_ref, u_ref,] d, m)` | Each form under the measured disturbance d. | a `MeasuredDisturbance` (`ND > 0`), in place of the forms without d. |
| `track(u, …)` | In place of each `step` while another source drives the plant: its arguments, after the input applied u. | Beside each `step`. |
| `predict()` | The time update with the input applied, which becomes the base of the next move. | Always. |
| `back_calculate(u_sat, u_ff)` | Records the input the plant received, where a stage after the law clamped the command or added the feedforward `u_ff`. The next move starts from it. | Always. |
| `applied()` | The input the next `predict()` uses: the last command, or the one `back_calculate` recorded after it. | Always. |
| `limits()`, `set_limits(lim)` | The limits in force (`design::MPCLimits`); changes them at run time. Refused (false, nothing changed) for an end that is NaN or ±Inf or a lower end above its upper one, on a `Law` or a `::Tunable` for a limit on `u` or d̂ that its design left out, and with an `InvariantSet` for a limit on `u`, `Δu`, outputs, or states other than the one in force. | Always. |
| `operating_point()` | The plant's point the law runs about: .x, .u and .y. | A design about a point. |
| `set_operating_point(op)` | Moves that point and keeps the absolute limits and the memory. Refused for an entry that is not finite, and with an `InvariantSet`. | A design about a point, except on a `Law<kRes, T>` with an estimator. |
| `set_input_target(u)` | Sets the input `Ru` pulls toward, held or one per move. Refused for an entry that is not finite. | Always. |
| `input_target()`, `input_target_preview()` | The input target of the first move; of each of the `NC` moves. | Always. |
| `clear_input_target()` | Undoes `set_input_target`: `Ru` pulls toward the target's input again. | Always. |
| `state_estimate()` | The estimate of the model's state, with the delay states of an `InputDelay` after the plant's. | An estimator. |
| `disturbance_estimate()` | The estimate d̂ of the disturbance. | A disturbance model. |
| `estimator` | The `FixedGainObserver` that estimates the state. Retune it with `estimator.set_gains(M)`, restart it with `estimator.reset(x0)`. | An estimator; an empty `NoEstimator` otherwise. |
| `qp_solver()` | The solver, with its warm start. `qp_solver().reset()` drops that. | Except on the `Law` of a design with no limits, which solves no QP. |
| `last_qp_status()` | The status of the last solve (`design::QPStatus`). | Always. |
| `last_iterations()` | The iterations of the last solve. | Always. |
| `last_cost()` | The QP's objective at the last solve. | Always. |
| `last_slack()` | How far the last solve relaxed the soft limits, 0 for not at all. | Always. |
| `reset()` | Returns the input applied to 0, or to the operating point's u, and clears what the last solve reported. The estimate stays: restart it with `estimator.reset(x0)`. | Always. |
| `valid()` | Whether the law has a design it runs. | Always. |

### Declarations

- `control();`: Returns the regulator's command at the last update: x* = 0, u* = 0 (about an operating point, at it).

```cpp
constexpr Command control();
```

- `control(d);`: Returns the regulator's command under the measured disturbance `d`, about the steady state under d that holds every output at 0.

```cpp
constexpr Command control(const ColVec<NM, T>& d);
```

- `control(y_ref);`: Returns the command that holds `y_ref`, at the last update.

```cpp
template<typename R = Reference>
constexpr Command control(const R& y_ref);
```

- `control(x_ref, u_ref);`: Returns the regulator's command about a planned trajectory (x*, u*), in x's and u's own units: absolute about an operating point.

```cpp
constexpr Command control(const ColVec<NXR, T>& x_ref, const ColVec<NU, T>& u_ref);
```

- `control(y_ref, d);`: Returns the command that holds `y_ref` under the measured disturbance `d`.

```cpp
template<typename R = Reference>
constexpr Command control(const R& y_ref, const ColVec<NM, T>& d);
```

- `control(x_ref, u_ref, d);`: Returns the command of control(`d`) about a planned trajectory (x*, u*), to which the steady state's move under d adds.

```cpp
constexpr Command control(const ColVec<NXR, T>& x_ref,
                          const ColVec<NU, T>& u_ref,
                          const ColVec<NM, T>& d);
```

- `control(y_ref, x_ref, u_ref);`: Returns the command of control(`y_ref`) about a planned trajectory (x*, u*), which adds to the target's steady state: a difference from it.

```cpp
template<typename R = Reference>
constexpr Command control(const R& y_ref, const ColVec<NXR, T>& x_ref, const ColVec<NU, T>& u_ref);
```

- `control(y_ref, x_ref, u_ref, d);`: Returns the command of control(`y_ref`, `d`) about a planned trajectory (x*, u*): the reference and its feedforward come first, then the measured disturbance.

```cpp
template<typename R = Reference>
constexpr Command control(const R& y_ref,
                          const ColVec<NXR, T>& x_ref,
                          const ColVec<NU, T>& u_ref,
                          const ColVec<NM, T>& d);
```

- `step(m);`: Runs one tick: `predict()`, update(`m`), then `control()`.

```cpp
constexpr Command step(const ColVec<NIn, T>& m);
```

- `step(d, m);`: Runs one tick: `predict()`, update(`m`), then control(`d`).

```cpp
constexpr Command step(const ColVec<NM, T>& d, const ColVec<NIn, T>& m);
```

- `step(y_ref, m);`: Runs one tick: `predict()`, update(`m`), then control(`y_ref`). The basic call.

```cpp
template<typename R = Reference>
constexpr Command step(const R& y_ref, const ColVec<NIn, T>& m);
```

- `step(x_ref, u_ref, m);`: Runs one tick: `predict()`, update(`m`), then control(`x_ref`, `u_ref`).

```cpp
constexpr Command step(const ColVec<NXR, T>& x_ref,
                       const ColVec<NU, T>& u_ref,
                       const ColVec<NIn, T>& m);
```

- `step(y_ref, d, m);`: Runs one tick: `predict()`, update(`m`), then control(`y_ref`, `d`).

```cpp
template<typename R = Reference>
constexpr Command step(const R& y_ref, const ColVec<NM, T>& d, const ColVec<NIn, T>& m);
```

- `step(x_ref, u_ref, d, m);`: Runs one tick: `predict()`, update(`m`), then control(`x_ref`, `u_ref`, `d`).

```cpp
constexpr Command step(const ColVec<NXR, T>& x_ref,
                       const ColVec<NU, T>& u_ref,
                       const ColVec<NM, T>& d,
                       const ColVec<NIn, T>& m);
```

- `step(y_ref, x_ref, u_ref, m);`: Runs one tick: `predict()`, update(`m`), then control(`y_ref`, `x_ref`, `u_ref`).

```cpp
template<typename R = Reference>
constexpr Command step(const R& y_ref,
                       const ColVec<NXR, T>& x_ref,
                       const ColVec<NU, T>& u_ref,
                       const ColVec<NIn, T>& m);
```

- `step(y_ref, x_ref, u_ref, d, m);`: Runs one tick: `predict()`, update(`m`), then control(`y_ref`, `x_ref`, `u_ref`, `d`).

```cpp
template<typename R = Reference>
constexpr Command step(const R& y_ref,
                       const ColVec<NXR, T>& x_ref,
                       const ColVec<NU, T>& u_ref,
                       const ColVec<NM, T>& d,
                       const ColVec<NIn, T>& m);
```

- `track(u, m);`: Takes the place of step(m) while another source drives the plant: runs its `predict()` and update(m), then sets the memory so that the next command starts from `u`, the input applied.

```cpp
constexpr void track(const ColVec<NU, T>& u, const ColVec<NIn, T>& m);
```

- `track(u, d, m);`: Takes the place of step(d, m) while another source drives the plant: runs its `predict()` and update(m), then sets the memory so that the next command starts from `u`, the input applied.

```cpp
constexpr void track(const ColVec<NU, T>& u, const ColVec<NM, T>& d, const ColVec<NIn, T>& m);
```

- `track(u, y_ref, m);`: Takes the place of step(`y_ref`, m) while another source drives the plant: runs its `predict()` and update(m), then sets the memory so that the next command starts from `u`, the input applied.

```cpp
template<typename R = Reference>
constexpr void track(const ColVec<NU, T>& u, const R& y_ref, const ColVec<NIn, T>& m);
```

- `track(u, x_ref, u_ref, m);`: Takes the place of step(`x_ref`, `u_ref`, m) while another source drives the plant: runs its `predict()` and update(m), then sets the memory so that the next command starts from `u`, the input applied.

```cpp
constexpr void track(const ColVec<NU, T>& u,
                     const ColVec<NXR, T>& x_ref,
                     const ColVec<NU, T>& u_ref,
                     const ColVec<NIn, T>& m);
```

- `track(u, y_ref, d, m);`: Takes the place of step(`y_ref`, d, m) while another source drives the plant: runs its `predict()` and update(m), then sets the memory so that the next command starts from `u`, the input applied.

```cpp
template<typename R = Reference>
constexpr void track(const ColVec<NU, T>& u,
                     const R& y_ref,
                     const ColVec<NM, T>& d,
                     const ColVec<NIn, T>& m);
```

- `track(u, x_ref, u_ref, d, m);`: Takes the place of step(`x_ref`, `u_ref`, d, m) while another source drives the plant: runs its `predict()` and update(m), then sets the memory so that the next command starts from `u`, the input applied.

```cpp
constexpr void track(const ColVec<NU, T>& u,
                     const ColVec<NXR, T>& x_ref,
                     const ColVec<NU, T>& u_ref,
                     const ColVec<NM, T>& d,
                     const ColVec<NIn, T>& m);
```

- `track(u, y_ref, x_ref, u_ref, m);`: Takes the place of step(`y_ref`, `x_ref`, `u_ref`, m) while another source drives the plant: runs its `predict()` and update(m), then sets the memory so that the next command starts from `u`, the input applied.

```cpp
template<typename R = Reference>
constexpr void track(const ColVec<NU, T>& u,
                     const R& y_ref,
                     const ColVec<NXR, T>& x_ref,
                     const ColVec<NU, T>& u_ref,
                     const ColVec<NIn, T>& m);
```

- `track(u, y_ref, x_ref, u_ref, d, m);`: Takes the place of step(`y_ref`, `x_ref`, `u_ref`, d, m) while another source drives the plant: runs its `predict()` and update(m), then sets the memory so that the next command starts from `u`, the input applied.

```cpp
template<typename R = Reference>
constexpr void track(const ColVec<NU, T>& u,
                     const R& y_ref,
                     const ColVec<NXR, T>& x_ref,
                     const ColVec<NU, T>& u_ref,
                     const ColVec<NM, T>& d,
                     const ColVec<NIn, T>& m);
```

- `update(m);`: Takes the measurement `m`: the plant's state, or its outputs with an estimator.

```cpp
constexpr void update(const ColVec<NYM, T>& m);
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `NX` | States of the prediction model: the plant's, then NU per period of an `InputDelay`. |
| `NU` | Inputs. |
| `NY` | Outputs the QP predicts and weights: every row of the plant's C. |
| `NP` | Prediction horizon [steps]. |
| `NC` | Control horizon [moves]. |
| `ND` | Measured-disturbance inputs (0: none). |
| `T` | Scalar type. |
| `Solver` | QP solver, named without a size. |
| `NT_max` | Rows held for the terminal set of an `InvariantSet` (0: none). |
| `NXC` | States with limits (a `StateLimits`; 0: none). |
| `NYC` | Outputs with limits (an `OutputLimits`; 0: none). |
| `NID` | Input delay states per input (0: none). |
| `NH` | Outputs held at `y_ref` (0: none, the regulator). |
| `NDU` | Inputs with a move limit (an `ActuatorRateLimits`: NU; 0: none). |
| `Estimator` | The estimator: a `FixedGainObserver`, or `NoEstimator` on the measured state. |
| `OP` | Whether the design runs about an operating point. |
| `NUC` | Inputs with limits: NU, or 0 on the Law and the ::Tunable of a `constexpr` design without an `ActuatorLimits`. |

## Compare with MATLAB®

Compare with MATLAB®'s mpcmove(mpcobj, xc, ym, r, v).
