# InitialEstimate

Starts a recursive estimator from the estimate given, one entry per state or parameter.

Header <damp/design/options.hpp>, Kind design::kind::InitialEstimate, Category Estimators

## Description

Write it as `InitialEstimate{1.25, -0.5}` or `InitialEstimate{{1.25, -0.5}}`. The count comes from the list, and the scalar from its first entry (`double` for an integer). Left out, the estimate starts from 0, or from the plant's point on a design about one. The runtime starts from x̂₀, and its `reset()` returns to it. A count other than the design's states or parameters does not compile, and an entry that is not finite is refused with `DesignStatus::invalid_parameter`.

On a filter (a Kalman filter, an observer, an MHE, and the filter of an LQG, an LQGI, or an MPC) the entries are the `x0` of the runtime's `reset(x0)`, in the same frame: absolute, as `state_estimate()` reports it: the plant's states, then an `InputDelay`'s delay states and an `OutputDelay`'s late readings. A Kalman filter or an observer with a disturbance model takes those alone, d̂ then starting from 0, or those and then d̂₀; an MHE takes every state of its model, d̂ included, as its `reset(x0)` does. About an operating point x̂₀ stays where it is when `set_operating_point(op)` moves the point, as the estimate and the limits do; without it the filter starts from the point, wherever it is. A design that leaves it out costs its `Law` no code and no memory.

## Fields

```cpp
design::InitialEstimate{…}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.values` | `T[NP]` | Starting estimate, one entry per state or parameter (default 0). |

## Designs

- `design::encoder_tracker`

Two entries, the state the tracker starts from: its position in counts, then its speed in counts/s, which `reset()` with no argument returns to. Another number of entries does not compile.

- `design::first_order_plant_estimator`

The estimate `θ = (a, b)` starts from, as in `design::rls`. From a nameplate τ₀ and K₀, give a = exp(−Ts/τ₀) and b = K₀·(1 − a).

- `design::kalman`

x̂₀ of both runtimes, as their `reset(x0)` takes it: one entry per state of the model before the disturbance (the plant's, an `InputDelay`'s delay states, and an `OutputDelay`'s late readings), or one per state with d̂₀ last. The result holds it less the point, `x0`.

- `design::mhe`

The state the estimator starts from and `MHE::reset()` returns to, the `x0` of `reset(x0)`: one entry per state of the design's model, as `state()` reports it, so the plant's states, then the input delay states, the late readings', and d. About an operating point it is absolute, and `set_operating_point` leaves it where it is. Left out, the estimate starts from 0, or the point about one, wherever it is.

- `design::mpc`

x̂₀ of the MPC's filter, which the law's `reset()` returns to, as `estimator.reset(x0)` takes it. Only an MPC with a filter spec takes it.

- `design::observer`

x̂₀ of the runtime, as its `reset(x0)` takes it: one entry per state of the model before the disturbance (the plant's, an `InputDelay`'s delay states, and an `OutputDelay`'s late readings), or one per state with d̂₀ last.

- `design::rls`

The estimate `θ₀` the runtime starts from and `reset()` returns to, projected into the `ParameterLimits`. Use it to start from nameplate values. `p0` then sets how far the data may move the estimate from them.

- `design::state_feedback`

x̂₀ of the law's filter, which the law's `reset()` returns to, as `estimator.reset(x0)` takes it. Only a law with a filter spec takes it.
