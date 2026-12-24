# StateFeedback

Runs a state-feedback law, `u = u* − K·(x̂ − x*)`, on the measured state or on an estimator's estimate of it.

Header <damp/controllers/state_feedback_runtime.hpp>, Category State feedback (MIMO)

## Description

One type runs every design of `design::state_feedback`, whichever options it took. `StateFeedback law{res.as<float>()}` deduces the law from the result, and `Law<kRes, float>` names it for a struct member. `StateFeedback law{K}` runs a gain of your own on the measured state.

```cpp
// A DC motor: x = [angle, speed], u = voltage, y = angle
constexpr double kTs = 0.001; // [s]
constexpr StateSpace motor{
    .A = Matrix{{0.0, 1.0}, {0.0, -20.0}},
    .B = Matrix{{0.0}, {200.0}},
    .C = Matrix{{1.0, 0.0}},
};
static constexpr auto kRes = design::state_feedback(motor, kTs, design::LQRCost{.Q = diag(100.0, 0.01), .R = 0.1}, design::IntegralAction{.Q = 1000.0});
static constinit StateFeedback law{kRes.as<float>()};

// Each tick: the angle held at angle_ref, from the measured angle and speed
float motor_tick(float angle_ref, const ColVec<2, float>& x) {
    return law.step(angle_ref, x);
}
```

#### Kinds

The design's options pick the kind of law. Each kind's name is an alias of this type that takes only that kind's design: `LQG law{res}` refuses the design of an LQI, with a message.

| The design's options | Kind | `update(m)` takes | `y_ref` |
| --- | --- | --- | --- |
| none | `LQR` | the plant's state x | none: the regulator |
| `TrackedOutputs` | `LQR` | x | the tracked outputs, held through the steady-state target |
| `IntegralAction` | `LQI` | x | the tracked outputs, each integrated one held without offset |
| an estimator (a `KalmanNoise`, `ObserverPoles`, or an `ObserverGain`) | `LQG` | the reading y | none, or the tracked outputs with a `TrackedOutputs` |
| an estimator and a disturbance model | `LQG` | y | the tracked outputs, held without offset through the target under d̂ |
| an estimator and an `IntegralAction` | `LQGI` | y | the tracked outputs, each integrated one held without offset |

A `MeasuredDisturbance`, an `InputDelay`, an `OutputDelay` (with an estimator), `ActuatorLimits`, `ActuatorRateLimits`, a `DemandLimit`, or a `Handover` adds to any kind and leaves it that kind.

What a design does not have is not there to call: the function does not compile, and the data member is an empty type with no storage.

#### Tick order

`step()` is one tick: `predict()`, then `update(m)`, then `control()`. To write the command as soon as it is computed, call the parts yourself, with the next sample's `predict()` last (Guide: Tick):

```cpp
law.update(m);              // the state x, or the reading y with an estimator
u = law.control(y_ref);
write(sat(u));
law.back_calculate(sat(u)); // where a stage after the law clamps
law.predict();
```

On the measured state, with no integrators and no `InputDelay`, `predict()` does nothing. On the measured state without an `InputDelay`, `step()` hands x straight to the law and does not keep it, so a `control()` after a `step()` reads the state of the last `update()`.

#### Arguments

The arguments go in one order: `y_ref`, then a planned trajectory `x_ref, u_ref`, then the measured disturbance `d`, then the measurement `m`. `control()` takes the ones before `m`. The forms of one law differ in their number of arguments.

With one input (`NU = 1`) the command is a number of type `T`, as on a SISO law, and so is what `applied()` returns. `u`, `u_ref`, `u_sat`, `u_ff`, and a one-entry `y_ref`, `d`, or `m` take a number too. With more inputs the command is a `ColVec<NU, T>`. The law names these types: `Command` is the command, `State` is `x_ref`, a `ColVec` of the plant's states, and `Measurement` is `m`, the plant's state on a law that measures it, else the readings `y` of its estimator.

#### Reference

A regulator takes no `y_ref`. It drives the state to 0, or to the operating point of a design about one. With `TrackedOutputs`, an `IntegralAction`, or a disturbance model, the law takes `y_ref` and holds those outputs at it, through the steady state `(x*, u*)` of the model for that `y_ref`.

`x_ref` and `u_ref` feed a planned trajectory forward. Beside `y_ref` they are a difference, which adds to the target's steady state. On a regulator they are the trajectory itself, in the units of x and u.

#### What the options add to the law

- With an `IntegralAction`, the integrators ξ accumulate `y_ref − Ci·y`, and the law is `u = u* − K·[x̂ − x*; ξ]`. The output y is `C·x + D·u` on the measured state, and the last reading with an estimator.

- With a disturbance model, the estimator is on `[x; d]`, and the target holds the tracked outputs at `y_ref` under the estimate d̂.

- With a `MeasuredDisturbance`, the target is the steady state under the d each tick takes. An estimator takes d as a known input, after u.

- With an `InputDelay`, the law's model also holds the commands still on their way. On the measured state, `update()` still takes the plant's state, and `predict()` shifts the applied input into the delay states, so it has to run every tick. An estimator carries the delay states in its model. `x_ref` is the plant's, and the delay states' reference is `u_ref`.

#### Limits

The command is clamped into the `ActuatorLimits`, and its move into the `ActuatorRateLimits`. A `DemandLimit` bounds what the outer terms ask of one state, and `DemandLimits` nests several caps on it. The integrators are clamped into `IntegralAction::limits`, and d̂ into the `DisturbanceLimits`. A limit the design leaves out is unbounded. `limits()` reads them, and `set_limits()` changes them at run time (Guide: Limits and anti-windup). They are a `design::StateFeedbackLimits`, whose fields a law that lacks the feature leaves empty:

| Field | Bounds | From the design's option |
| --- | --- | --- |
| `actuator` | the command u, per input | `ActuatorLimits` |
| `actuator_rate` | the command's move, per input, in u's units per second | `ActuatorRateLimits` |
| `integral` | the integrators ξ, in the error's units times seconds | `IntegralAction::limits` |
| `demand` | what the outer terms ask of one state; `{}` turns it off | `DemandLimit` or `DemandLimits` |
| `disturbance` | the disturbance estimate d̂, in d's units | `DisturbanceLimits` |

To change one, read them, edit them, and set them back: `auto lim = law.limits(); lim.actuator.upper(0) = 12.0f; law.set_limits(lim);`.

`predict()` holds the integrators against the clamps on the command: by conditional integration, or by back-calculation where the design gives a tracking time. It moves the estimator and the delay states on the clamped command, so a clamp is not taken for a disturbance. Where a stage after the law clamps too, call `back_calculate(u_sat)` before `predict()`.

#### Operating point

A design on a linearization, or with an `OperatingPoint` option, runs about that point, and everything the law takes and reports is in absolute units: the state or the reading, `y_ref`, the command, the limits, the estimate, the target, and a trajectory given without `y_ref`. `x_ref` and `u_ref` beside `y_ref` are still a difference from the target, and d̂ is a difference too.

#### Handing over

While another source drives the plant (an operator, another law), call `track(u, …)` in place of `step(…)`: the same arguments, after the input applied u. It runs the same `predict()` and `update()`, then sets the memory that starts the next command from u. The integrators of an LQI or an LQGI are preloaded, and an estimator predicts with u. A law with nothing to preload hands over with its own command, unless its design took a `design::Handover`, which fades the difference (Guide: Bumpless transfer).

#### A design that failed

A failed design, or a continuous one, does not compile when it is constant-evaluated, and the error names its status (`invalid_sample_time` for a continuous one). At run time it leaves `valid()` false, and `control()` returns 0. A law default-constructed, such as `Law<kRes, T>::Dense law;`, has no design and behaves the same, until a design is assigned or `set_gains(res)` installs one. An `LQR` that runs on `K` alone also takes `set_gains(K)`.

Note

Compare with Drake's `LinearQuadraticRegulator(system, context, Q, R)`, u = u₀ − K(x − x₀) about the context, and python-control's `create_statefbk_iosystem`, u = u_d − K(x − x_d): the same law about the point.

## Other names

| Name | What it is |
| --- | --- |
| `LQG` | Runs an LQG, an LQR on an estimator's estimate: the `StateFeedback` of a design with an estimator and no integrators. |
| `LQGI` | Runs an LQGI, an LQI on an estimator's estimate: the `StateFeedback` of a design with an estimator and integrators. |
| `LQI` | Runs an LQI on the measured state: the `StateFeedback` of a design with integrators and no estimator. |
| `LQR` | Runs an LQR on the measured state: the `StateFeedback` of a design with no integrators and no estimator. |

## Designs

| Design | What it does |
| --- | --- |
| `state_feedback` | Designs an LQR, LQI, LQG, or LQGI, or a state-feedback law whose gain is placed or given, that regulates the plant to zero or holds its outputs at `y_ref`. |

## Construction

- `StateFeedback();`: Constructs a law with no design: `valid()` is false and `control()` returns 0, until a design is assigned or `set_gains` installs one.

```cpp
constexpr StateFeedback();
```

- `StateFeedback(gain);`: Runs the gain `gain`, K in u = −K·x, on the measured state, valid when every entry is finite.

```cpp
constexpr StateFeedback(const Matrix<S.nu, S.nx, T>& gain);
```

A move limit needs a design's sample period, so a law with one is not valid from a gain alone.

- `StateFeedback(result);`: Runs a design of `design::state_feedback`, with any options and in any scalar.

```cpp
template<class R>
constexpr StateFeedback(const R& result);
```

Takes the gain, and the estimator, the integrators, the target, and the limits the result carries. A `Law<kRes, T>` reads them from its type instead.

## Object functions

| Member | What it is | Present |
| --- | --- | --- |
| `update(m)` | The measurement update: holds the state x, or corrects the estimate with the reading y. | Always. |
| `control(…)`, `step(…)` | The command u; one whole tick, which takes the measurement m last. | In the forms below. |
| `control()`, `step(m)` | The regulator. | No `y_ref` and no measured d. |
| `control(x_ref, u_ref)`, `step(x_ref, u_ref, m)` | The regulator about a planned trajectory, absolute about an operating point. | No `y_ref` and no measured d. |
| `control(y_ref)`, `step(y_ref, m)` | The law holding `y_ref`. | Tracked outputs. |
| `control(y_ref, x_ref, u_ref)`, `step(y_ref, x_ref, u_ref, m)` | The same about a planned trajectory, a difference from the target's steady state. | Tracked outputs. |
| `control([y_ref,] [x_ref, u_ref,] d)`, `step([y_ref,] [x_ref, u_ref,] d, m)` | Each form under the measured disturbance d. | A `MeasuredDisturbance`, in place of the forms without d. |
| `track(u, …)` | In place of each `step` while another source drives the plant: its arguments, after the input applied u. | Beside each `step`. |
| `predict()` | The time update with the input applied: the integrators, the estimator, and the delay states. | Always. |
| `back_calculate(u_sat, u_ff)` | Records the input the plant received, where a stage after the law clamped the command or added the feedforward `u_ff`. | Always. |
| `applied()` | The input the next `predict()` uses: the last command, or the one `back_calculate` recorded after it. | A law that keeps it: with integrators, an estimator, or delay states. |
| `limits()`, `set_limits(lim)` | The limits in force (`design::StateFeedbackLimits`); changes them at run time. Refused (false, nothing changed) for an end that is NaN or ±Inf, a lower end above its upper one, or a demand limit this law cannot hold, and on a `::Tunable` for a limit its design left out. | `limits()` always, `set_limits` except on a `Law<kRes, T>`. |
| `gains()` | The gain K in force, dense, by value. | Always. |
| `set_gains(K)` | Retunes K alone, and recomputes the integrators' anti-windup maps from it. Refused for an entry that is not finite, a K whose maps cannot be formed, on a `::Tunable` for a nonzero where the design has an exact 0, and on a law that is not `valid()` unless K is all it runs on. | Except on a `Law<kRes, T>`. |
| `set_gains(res)` | Installs a redesign of the same shape: the gain, the estimator's model and gain, the target, and the tracking time. The limits and the memory stay. Refused for a failed or continuous result, an entry that is not finite, a negative tracking time, and on a `::Tunable` for a nonzero where the design has an exact 0. | Except on a `Law<kRes, T>`. |
| `operating_point()` | The plant's point the law runs about: .x and .u, and .y with an estimator. | A design about a point. |
| `set_operating_point(op)` | Moves that point and keeps the gain, the absolute limits, and the memory. Refused for an entry that is not finite. | A design about a point, except on a `Law<kRes, T>`. |
| `state_estimate()` | The estimate x̂ of the plant's state. | An estimator. |
| `disturbance_estimate()` | The estimate d̂ of the disturbance. | A disturbance model. |
| `tracking_time()` | The integrators' back-calculation tracking time [s], 0 for conditional integration. | Integrators. |
| `reset()` | Clears the integrators and the memory of the input applied, and returns the estimate to its start: the design's `InitialEstimate`, else 0 or the operating point, d̂ to 0. `estimator.reset(x0)` restarts the estimate elsewhere. | Always. |
| `valid()` | Whether the law has a design it runs. | Always. |
| `K` | The gain on [x; ξ]: a `Matrix`, or on a `constexpr` design's `Law` its nonzeros, read as `K(i, j)`. | Always. |
| `integral` | The integrators, their state in `integral.xi`. | Integrators. |
| `estimator` | The `FixedGainObserver` that estimates the state. | An estimator. |
| `target` | The steady-state target: `target.equilibrium(y_ref)` is the state and the input it holds. | Tracked outputs or a `MeasuredDisturbance`, except on a `constexpr` design's `Law` whose `.reference_weight` is 0. |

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
constexpr Command control(const State& x_ref, const ColVec<NU, T>& u_ref);
```

- `control(y_ref, d);`: Returns the command that holds `y_ref` under the measured disturbance `d`.

```cpp
template<typename R = Reference>
constexpr Command control(const R& y_ref, const ColVec<NM, T>& d);
```

- `control(x_ref, u_ref, d);`: Returns the command of control(`d`) about a planned trajectory (x*, u*), to which the steady state's move under d adds.

```cpp
constexpr Command control(const State& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NM, T>& d);
```

- `control(y_ref, x_ref, u_ref);`: Returns the command of control(`y_ref`) about a planned trajectory (x*, u*), which adds to the target's steady state: a difference from it.

```cpp
template<typename R = Reference>
constexpr Command control(const R& y_ref, const State& x_ref, const ColVec<NU, T>& u_ref);
```

- `control(y_ref, x_ref, u_ref, d);`: Returns the command of control(`y_ref`, `d`) about a planned trajectory (x*, u*): the reference and its feedforward come first, then the measured disturbance.

```cpp
template<typename R = Reference>
constexpr Command control(const R& y_ref,
                          const State& x_ref,
                          const ColVec<NU, T>& u_ref,
                          const ColVec<NM, T>& d);
```

- `step(m);`: Runs one tick: `predict()`, update(`m`), then `control()`.

```cpp
constexpr Command step(const Measurement& m);
```

- `step(d, m);`: Runs one tick: `predict()`, update(`m`), then control(`d`).

```cpp
constexpr Command step(const ColVec<NM, T>& d, const Measurement& m);
```

- `step(y_ref, m);`: Runs one tick: `predict()`, update(`m`), then control(`y_ref`). The basic call.

```cpp
template<typename R = Reference>
constexpr Command step(const R& y_ref, const Measurement& m);
```

- `step(x_ref, u_ref, m);`: Runs one tick: `predict()`, update(`m`), then control(`x_ref`, `u_ref`).

```cpp
constexpr Command step(const State& x_ref, const ColVec<NU, T>& u_ref, const Measurement& m);
```

- `step(y_ref, d, m);`: Runs one tick: `predict()`, update(`m`), then control(`y_ref`, `d`).

```cpp
template<typename R = Reference>
constexpr Command step(const R& y_ref, const ColVec<NM, T>& d, const Measurement& m);
```

- `step(x_ref, u_ref, d, m);`: Runs one tick: `predict()`, update(`m`), then control(`x_ref`, `u_ref`, `d`).

```cpp
constexpr Command step(const State& x_ref,
                       const ColVec<NU, T>& u_ref,
                       const ColVec<NM, T>& d,
                       const Measurement& m);
```

- `step(y_ref, x_ref, u_ref, m);`: Runs one tick: `predict()`, update(`m`), then control(`y_ref`, `x_ref`, `u_ref`).

```cpp
template<typename R = Reference>
constexpr Command step(const R& y_ref,
                       const State& x_ref,
                       const ColVec<NU, T>& u_ref,
                       const Measurement& m);
```

- `step(y_ref, x_ref, u_ref, d, m);`: Runs one tick: `predict()`, update(`m`), then control(`y_ref`, `x_ref`, `u_ref`, `d`).

```cpp
template<typename R = Reference>
constexpr Command step(const R& y_ref,
                       const State& x_ref,
                       const ColVec<NU, T>& u_ref,
                       const ColVec<NM, T>& d,
                       const Measurement& m);
```

- `track(u, m);`: Takes the place of step(m) while another source drives the plant: runs its `predict()` and update(m), then sets the memory so that the next command starts from `u`, the input applied.

```cpp
constexpr void track(const ColVec<NU, T>& u, const Measurement& m);
```

- `track(u, d, m);`: Takes the place of step(d, m) while another source drives the plant: runs its `predict()` and update(m), then sets the memory so that the next command starts from `u`, the input applied.

```cpp
constexpr void track(const ColVec<NU, T>& u, const ColVec<NM, T>& d, const Measurement& m);
```

- `track(u, y_ref, m);`: Takes the place of step(`y_ref`, m) while another source drives the plant: runs its `predict()` and update(m), then sets the memory so that the next command starts from `u`, the input applied.

```cpp
template<typename R = Reference>
constexpr void track(const ColVec<NU, T>& u, const R& y_ref, const Measurement& m);
```

- `track(u, x_ref, u_ref, m);`: Takes the place of step(`x_ref`, `u_ref`, m) while another source drives the plant: runs its `predict()` and update(m), then sets the memory so that the next command starts from `u`, the input applied.

```cpp
constexpr void track(const ColVec<NU, T>& u,
                     const State& x_ref,
                     const ColVec<NU, T>& u_ref,
                     const Measurement& m);
```

- `track(u, y_ref, d, m);`: Takes the place of step(`y_ref`, d, m) while another source drives the plant: runs its `predict()` and update(m), then sets the memory so that the next command starts from `u`, the input applied.

```cpp
template<typename R = Reference>
constexpr void track(const ColVec<NU, T>& u,
                     const R& y_ref,
                     const ColVec<NM, T>& d,
                     const Measurement& m);
```

- `track(u, x_ref, u_ref, d, m);`: Takes the place of step(`x_ref`, `u_ref`, d, m) while another source drives the plant: runs its `predict()` and update(m), then sets the memory so that the next command starts from `u`, the input applied.

```cpp
constexpr void track(const ColVec<NU, T>& u,
                     const State& x_ref,
                     const ColVec<NU, T>& u_ref,
                     const ColVec<NM, T>& d,
                     const Measurement& m);
```

- `track(u, y_ref, x_ref, u_ref, m);`: Takes the place of step(`y_ref`, `x_ref`, `u_ref`, m) while another source drives the plant: runs its `predict()` and update(m), then sets the memory so that the next command starts from `u`, the input applied.

```cpp
template<typename R = Reference>
constexpr void track(const ColVec<NU, T>& u,
                     const R& y_ref,
                     const State& x_ref,
                     const ColVec<NU, T>& u_ref,
                     const Measurement& m);
```

- `track(u, y_ref, x_ref, u_ref, d, m);`: Takes the place of step(`y_ref`, `x_ref`, `u_ref`, d, m) while another source drives the plant: runs its `predict()` and update(m), then sets the memory so that the next command starts from `u`, the input applied.

```cpp
template<typename R = Reference>
constexpr void track(const ColVec<NU, T>& u,
                     const R& y_ref,
                     const State& x_ref,
                     const ColVec<NU, T>& u_ref,
                     const ColVec<NM, T>& d,
                     const Measurement& m);
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `S` | The sizes and parts (`LqShape`): states, inputs, integrators, outputs, held outputs, input delay states, the filter's disturbance states (Est's), measured disturbances, move limits, the operating point's outputs, demand caps, and a Handover's fade. |
| `Est` | The estimator: a `FixedGainObserver`, or `NoEstimator` on the measured state. |
| `T` | Scalar. |
| `Store` | Where the matrices live: in the object, dense (the default), or on a `constexpr` design's nonzeros, as `Law<kRes, T>` and its `::Tunable` name it. |

## Compare with MATLAB®

Compare with MATLAB®'s `lqr`, `lqrd`, `lqi`, `lqg`, and `lqgtrack`.
