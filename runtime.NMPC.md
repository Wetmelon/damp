# NMPC

Runs a nonlinear MPC, which plans ahead on the plant's nonlinear equations on every tick.

Header <damp/controllers/nmpc.hpp>, Category Model predictive control

## Description

Runs a design of `design::nmpc`, on the measured state or an estimate of it, such as an `ExtendedKalmanFilter`'s on the same model:

```cpp
// kSwingUp: as on design::nmpc's page
static constinit Law<kSwingUp, float> law;

float tick(const ColVec<4, float>& x) {
    return law.step(x); // the force, inside its limits
}
```

`step(x)` is `predict()`, `update(x)`, and `control()`. Call them apart for the least delay from the reading to the command: `update` and `control` right after the reading, and `predict` once the command is out. `predict` holds most of the work, the model along the plan, and `control` solves the QP.

A tick on a Cortex-M4F executes 0.23 million instructions for a cart-pole (4 states) over 10 steps, and 0.7 million over 40, where the worst one, after a blow, takes 3.8 million: 23 ms at 168 MHz at the least. `-O3` halves the usual tick. Its stack is about as large as the law itself.

The law's memory is its plan: NP·(NX² + 2·NX·NU + NU²) numbers for the model along it and the law about it, and (NP·NU)² or so for each kind of limit.

## Designs

| Design | What it does |
| --- | --- |
| `nmpc` | Designs a model predictive controller for a plant that one linear model does not describe, such as a pendulum that swings up, a vehicle, or a quadrotor that flips. |

## Construction

- `NMPC();`: Constructs a law with no design: `valid()` is false and the tick returns 0, until a design is assigned or `set_gains` installs one.

```cpp
constexpr NMPC();
```

- `NMPC(result);`: Runs a design of `design::nmpc`.

```cpp
constexpr NMPC(const Design& result);
```

A failed design does not compile when it is constant-evaluated. At run time it leaves `valid()` false. A `Law<kRes, T>` reads the design from its type instead.

## Object functions

| Member | What it is |
| --- | --- |
| `step(x)` | One tick: the command that brings the plant to the operating point. |
| `step(x_ref, u_ref, x)` | One tick toward `x_ref`, a state where the plant rests under `u_ref`. |
| `step(x_ref, u_ref, x) with a StatePreview and an InputPreview` | One tick along a planned trajectory: the references now and at every step of the plan. |
| `track(u, x)` | In place of `step` while another source drives the plant. |
| `predict()``update(x)``control(…)` | The parts of a tick. |
| `planned_states()``planned_inputs()` | The plan of the last tick, from now on. |
| `last_iterations()``last_qp_status()` | What the last tick's QP took, and how it ended. |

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

- `step(x_ref, u_ref, x);`: Runs one tick along a planned trajectory: `predict()`, update(`x`), then control(`x_ref`, `u_ref`).

```cpp
constexpr Command step(const StatePreview& x_ref, const InputPreview& u_ref, const State& x);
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

- `predict();`: Moves the plan on by a period, and reads the model along it.

```cpp
constexpr void predict();
```

Nothing before the first `control()`, which starts a plan.

- `update(x);`: Takes the state `x`, measured or estimated.

```cpp
constexpr void update(const State& x);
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

- `control(X x_ref, ColVec<NU, T> u_ref);`: Returns the regulator's command about a planned trajectory (x*, u*), in x's and u's own units: absolute about an operating point.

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

- `control(StatePreview x_ref, InputPreview u_ref);`: Returns the command that follows a planned trajectory from the state of the last `update()`, its references those now and at every step of the plan.

```cpp
constexpr Command control(const StatePreview& x_ref, const InputPreview& u_ref);
```

- `planned_states();`: Returns the states of the plan: the last tick's, and after each step from there.

```cpp
constexpr const StatePreview& planned_states() const;
```

- `planned_inputs();`: Returns the inputs of the plan, one for each step.

```cpp
constexpr const InputPreview& planned_inputs() const;
```

- `last_iterations();`: Returns the iterations that the last tick's QP took: 0 while no limit is active.

```cpp
constexpr size_t last_iterations() const;
```

- `last_qp_status();`: Returns how the last tick's QP ended. `NonFinite` says that no plan from the state is finite: the command is the last one, and the next tick starts a new plan.

```cpp
constexpr QPStatus last_qp_status() const;
```

- `valid();`: Returns whether it has a design it runs.

```cpp
constexpr bool valid() const;
```

- `back_calculate(u_sat, u_ff);`: Records the command that the plant received, where a stage after the law changed it.

```cpp
constexpr void back_calculate(const Input& u_sat, const Input& u_ff = {});
```

| Argument | Meaning |
| --- | --- |
| `u_sat` | The command applied. |
| `u_ff` | What was added to the law's command on the way, which the model does not know: the law takes `u_sat` less this for its own. |

- `reset();`: Forgets the plan: the next tick starts one at its state.

```cpp
constexpr void reset();
```

- `last_command();`: Returns the last command, or the one that `back_calculate()` recorded in its place.

```cpp
constexpr auto last_command() const;
```

- `saturated();`: Returns whether a limit holds the last command: one on it, or one on its rate.

```cpp
constexpr bool saturated() const;
```

- `sample_time();`: Returns the sample time [s].

```cpp
constexpr T sample_time() const;
```

- `actuator_limits();`: Returns the limits on the command.

```cpp
constexpr design::ActuatorLimits<NU, T> actuator_limits() const;
```

- `actuator_rate_limits();`: Returns the limits on the command's rate, per second.

```cpp
constexpr design::ActuatorRateLimits<NU, T> actuator_rate_limits() const;
```

- `state_limits();`: Returns the limits on the states, with the design's list and softness.

```cpp
constexpr design::StateLimits<NXC, T> state_limits() const;
```

- `set_limits(opts...);`: Changes the limits given, each as the design's option, from the next tick on, and keeps the others.

```cpp
template<typename... Opts>
constexpr bool set_limits(const Opts&... opts);
```

Refused (false, nothing changed) for a limit that is not a box, and for a `StateLimits` with other states or another softness than the design's. A kind that the design has none of does not compile.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `operating_point();`: Returns the point that the law brings the plant to where a tick gives no reference.

```cpp
constexpr design::OperatingPoint<NX, NU, 0, T> operating_point() const;
```

- `set_operating_point(point);`: Moves the operating point, and keeps the cost: false, nothing changed, for a point with an entry that is not finite.

```cpp
template<size_t GX, size_t GU, size_t GY, typename U>
constexpr bool set_operating_point(const design::OperatingPoint<GX, GU, GY, U>& point);
```

The plant has to rest there too. The cost of the plan's end stays the one of the design's point.

- `set_plant(model);`: Changes the model, such as one whose mass or load was estimated anew, and keeps the cost, the limits, and the plan.

```cpp
constexpr bool set_plant(const F& model);
```

Refused (false, nothing changed) for a model that gives no finite ẋ at the operating point.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `set_gains(result);`: Installs another design of the same sizes, and keeps the limits in force and the plan.

```cpp
constexpr bool set_gains(const Design& result);
```

Refused (false, nothing changed) for a failed design, one at another sample time, and one whose `StateLimits` lists other states. A `Law<kRes, T>` has no `set_gains`.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

## Template arguments

| Argument | Meaning |
| --- | --- |
| `S` | The sizes (an `NMPCShape`). |
| `F` | The model ẋ = f(x, u), callable in T. |
| `T` | Scalar type. |
| `Store` | Where the design lives: in the object (the default), or in the type, as `Law<kRes, T>` names it. |

## See also

- `design::nmpc`
