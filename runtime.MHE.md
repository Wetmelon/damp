# MHE

Runs a moving-horizon estimator, which fits the states over a window of samples to the readings and holds the estimate inside limits.

Header <damp/estimation/mhe.hpp>, Category Kalman filters and observers

## Description

Call `step(y, u)` once per sample, with the reading and the input applied over the period before it:

```cpp
// A tank: its level h [m] falls by 5 %/s through the outlet and rises 0.1 m/s per unit of inflow u
constexpr double     kTs = 0.1;
constexpr StateSpace kTank{.A = Matrix{{-0.05}}, .B = Matrix{{0.1}}, .C = Matrix{{1.0}}};
constexpr design::StateLimits level{.states = {0}, .lower = 0.0}; // the level is never below 0
constexpr auto kRes = design::mhe<8>(kTank, kTs, design::KalmanNoise{.Q = 1e-4, .R = 1e-4}, level);
static constinit MHE estimator{kRes.as<float>()}; // a failed design does not compile

// Each tick, for low latency: the reading, a law on the estimate, then the prediction with its command
float tick(float level_read, float level_ref) {
    estimator.update(ColVec{level_read});
    const float u = 2.0F * (level_ref - estimator.state()[0]);
    estimator.predict(ColVec{u});
    return u;
}
// Or both in one call, with the inflow applied over the last period:
// const auto x_hat = estimator.step(ColVec{level_read}, ColVec{u_last});
```

`predict(u)` takes the input applied now, held over the coming period, and `update(y)` the reading at its end. `update` slides the window by one sample, solves the QP within the design's iteration budget, and holds the estimate of the current state. Call one `predict` and one `update` per sample. An update without a predict slides the window with the input of the last one, which the plant still holds, and a second predict replaces the input the next update takes.

#### Start-up

The window grows from the first sample to its NH + 1, and is the full-information estimator until then. The prior of its first state is the seed (the design's `InitialEstimate`, else 0 or the point, or reset(x0)'s) taken over the period to that sample. Its covariance is P∞, or with a `RecursiveArrival` the P₀ of the design's `InitialCovariance` or of reset(x0, P0). With no limit active the estimate is therefore the Kalman filter's from the same start on every tick, not only once the window is full: the steady-state filter's, or a `KalmanFilter`'s with a `RecursiveArrival`. A seed that is far off is held as if known to P∞, as the steady-state filter holds it. Where the start is uncertain, give it a P₀. The QP keeps its size while the window fills: the states without a sample are uncoupled from the rest and unbounded. The design holds the Hessian's factor for each length of the window, and with a `RecursiveArrival` a tick factors one block of it, its first state's.

#### What it reports

`state()` is the estimate on the design's model, [x; v; late readings; d]. After update it is the window's last state, and after predict its prediction A x̂ + B u, as `KalmanFilter`'s. The delay states of an `InputDelay` are the inputs applied, which predict shifts in (the window estimates them when an `InputDisturbance` adds d to them). Those of a late reading are the readings of the window states it was taken at. `window_state()` reads the smoothed window states: index 0 is the oldest and NH the current estimate, and one the window has no sample at yet reads the prior of the first that has.

A QP can give no estimate: it is infeasible or degenerate, or a reading is not finite (`last_qp_status()` is then neither Success nor `MaxIterations`). The prediction then stands, `last_status()` is refused, and the window moves on with the prediction as its last state.

#### Limits

`state_limits()` and `disturbance_limits()` return the bounds on the listed states and on d̂ as the design's options, and `set_limits()` takes them at run time, one or both. `last_slack()` reports how far the last solve relaxed the soft ones. After each update the window is projected onto its hard ends (a softness of 0, and d̂'s bounds), which it can leave by a little through rounding on an active bound, or through a solve cut short by the iteration budget. A soft end is left as the QP gave it.

#### Disturbance model

With a disturbance model the window estimates d with x. `state()` holds both, `state_estimate()` reads the model's states without d, and `disturbance_estimate()` reads d̂, as on `FixedGainObserver`. The estimate is absolute, as `KalmanFilter`'s on [x; d]. There is no target anchor: a law holds that (the `FixedGainObserver` of an LQG or MPC with a disturbance model).

#### Arrival cost

The arrival step is the Kalman step on the sample leaving the window. It refuses a departing input that is not finite (the arrival holds) and a reading that is not finite (the prediction stands). A reading dropped as NaN therefore costs the NH + 1 ticks it spends in the window, each QP `NonFinite` and the estimate the prediction, and nothing after. With a `RecursiveArrival` the step also propagates the arrival covariance, and the weight with it (`design::RecursiveArrival`). `last_arrival_status()` says whether the last step was taken.

#### Outliers

With an `InnovationGate` among the design's options, every reading is weighed before the window takes it: its NIS νᵀS⁻¹ν, with ν its difference from the reading that the prediction gives, and S the covariance that a `KalmanFilter` on the same readings has for it. One past the threshold is `rejected`, one that is not finite `refused`, and each costs its own tick alone: the prediction stands, and the later ticks solve the window without that reading. With no limit active the estimate and the NIS are those of a `KalmanFilter` with the same gate. While readings are rejected the covariance grows, so a plant that did jump is found again.

```cpp
constexpr auto kGated = design::mhe<8>(kTank, kTs, design::KalmanNoise{.Q = 1e-4, .R = 1e-4}, level,
                                       design::RecursiveArrival{}, design::InnovationGate{.max_nis = 6.63}); // rejects 1 % of good readings
static constinit Law<kGated, float> estimator;
// estimator.step(y, u) as before; estimator.last_status() == UpdateStatus::rejected after a glitch
```

#### Operating point

About an operating point (a design on a linearization, or with an `OperatingPoint` option) the window works in deviations from the point, and everything the estimator takes or reports is absolute: `predict` and `step` take the absolute input, `update` and `step` the absolute reading, and `state()`, `state_estimate()`, `window_state()`, `reset(x0)`, `state_limits()`, and `set_limits()` are absolute. On the model the point is `u_op` in each input delay state, `y_op` in each late reading's, and 0 on d. The estimate starts at the design's `InitialEstimate`, which is absolute too, or else at the point, and returns there after `reset()`. `set_operating_point(op)` moves the point and keeps the window's data and an `InitialEstimate`'s start where they are, in absolute units; without one the start is the point, which moves with it. The point is a member on every spelling, and a design without a point has none. The start is the design's, held with its data.

The window holds deviations from the point, so it keeps its precision in float far from zero.

#### A plant that changes

`set_gains(res)` installs a design on the plant's new model, linearized or identified again at run time. The readings and the inputs in the window stay, and the next `update` fits them on the new model.

## Designs

| Design | What it does |
| --- | --- |
| `mhe` | Designs a moving-horizon estimator (MHE), which fits the last NH + 1 states to the readings and holds the estimate inside limits. |

## Construction

- `MHE();`: Constructs an estimator with no design, which is not `valid()` until it is assigned one.

```cpp
constexpr MHE();
```

- `MHE(result, solver);`: Constructs the estimator from its design, at the design's `InitialEstimate`, or else at 0 or its operating point.

```cpp
constexpr MHE(const Result& result, const Solver& solver = Solver{});
```

A failed design does not compile when constant-evaluated, and the error names its status. At run time `valid()` is false, `step` holds the estimate without solving, and `last_status()` is refused.

| Argument | Meaning |
| --- | --- |
| `result` | The design, from `design::mhe`. |
| `solver` | The QP's solver, for another than the warm-started active set or one with settings. |

- `MHE(const Result&);`: Constructs the Law of a `constexpr` design, which its type holds: this starts its memory.

```cpp
constexpr MHE(const Result&);
```

## Object functions

- `predict(u);`: Takes the input that the plant holds over the coming period, and predicts the state at its end.

```cpp
constexpr void predict(const ColVec<NUT, T>& u);
```

The next `update` slides the window with this input. An estimator that is not `valid()` changes nothing.

| Argument | Meaning |
| --- | --- |
| `u` | The input applied, with a measured disturbance after it. |

- `update(y);`: Slides the window with the reading and the last input, and solves for the current state.

```cpp
constexpr void update(const ColVec<NY, T>& y);
```

`last_status()` is `ok` when the QP gave the estimate. `last_qp_status()` is then Success, or `MaxIterations`, where the estimate is the minimizer on the last active set, held to the hard limits. It is `refused` when the QP gave none, and the prediction stands. On an estimator that is not `valid()` it is `refused` and nothing else changes.

On a design with an `InnovationGate` every reading passes that gate first. One whose NIS passes the threshold is `rejected`, and one that is not finite `refused`: the prediction stands, no QP is solved, and the window goes on without that reading.

| Argument | Meaning |
| --- | --- |
| `y` | The reading, as it arrives where the design has an `OutputDelay`. |

- `update(y, gate);`: Slides the window with a reading behind a gate of its own, in place of the design's.

```cpp
constexpr void update(const ColVec<NY, T>& y, const design::InnovationGate<T>& gate);
```

A gate whose threshold is not finite and positive refuses the reading. The function is absent on a design without an `InnovationGate`, which holds no covariance to weigh a reading with.

| Argument | Meaning |
| --- | --- |
| `y` | The reading. |
| `gate` | The largest NIS taken, a χ² quantile for NY entries: `{.max_nis = 9.21F}` for two. |

- `step(y, u);`: Runs one tick, given the reading first and then the last input: predicts with the input, then updates with the reading.

```cpp
constexpr const ColVec<NXK, T>& step(const ColVec<NY, T>& y, const ColVec<NUT, T>& u);
```

With one input and one output, the two swapped compile too, so mind the order.

| Argument | Meaning |
| --- | --- |
| `y` | The reading taken now. |
| `u` | The input applied over the period before it, with a measured disturbance after it. |

Returns: The estimate, as `state()` gives it.

- `step(y, u, gate);`: Runs one tick with the reading behind a gate of its own, in place of the design's: predicts with the last input, then updates with the reading unless its NIS passes the threshold.

```cpp
constexpr const ColVec<NXK, T>& step(const ColVec<NY, T>& y,
                                     const ColVec<NUT, T>& u,
                                     const design::InnovationGate<T>& gate);
```

The function is absent on a design without an `InnovationGate`.

| Argument | Meaning |
| --- | --- |
| `y` | The reading taken now. |
| `u` | The input applied over the period before it, with a measured disturbance after it. |
| `gate` | The largest NIS taken, as `update(y, gate)` takes it. |

Returns: The estimate, as `state()` gives it.

- `state();`: Returns the estimate of the states of the design's model: the plant's, then the delay states, then the disturbance's.

```cpp
constexpr const ColVec<NXK, T>& state() const;
```

It is the window's last state after `update`, and the prediction after `predict`.

- `state_estimate();`: Returns the estimate of the model's states without the disturbance's, `state()`'s first entries.

```cpp
constexpr ColVec<NXE, T> state_estimate() const;
```

- `disturbance_estimate();`: Returns the estimate of the disturbance, the last ND entries of `state()`: a number where the model has one, else a `ColVec`, with no entries when ND = 0.

```cpp
constexpr auto disturbance_estimate() const;
```

With an `InputDisturbance` it is in the units of u and adds to u.

- `window_state(k);`: Returns the smoothed state `k` of the window, 0 the oldest and NH the current estimate. A larger index reads the current one.

```cpp
constexpr ColVec<NXK, T> window_state(size_t k) const;
```

- `set_state(x_new);`: Overwrites the estimate, as `state()` reports it, with its covariance, the last input, and the statuses kept.

```cpp
constexpr bool set_state(const ColVec<NXK, T>& x_new);
```

Use it after a tick to wrap an angle, or to move the estimate by a known jump. The next tick runs from `x_new`, as a Kalman filter's does: the readings in the window gave the estimate it replaces, so the window forgets them and fills again. Its covariance is the design's steady-state one, or with a `RecursiveArrival` the arrival's taken over the window's samples, which costs about NH ticks of a Kalman filter. A late reading of a state before the call is not used. To restart, use `reset(x0)`.

| Argument | Meaning |
| --- | --- |
| `x_new` | The estimate, as `state()` reports it. |

Returns: True when it is in force. False, with nothing changed, for an entry that is not finite, on an estimator that is not `valid()`, and where the covariance gives no weight that factors.

- `reset(x0);`: Restarts the estimator from the state `x0`, and forgets the window.

```cpp
constexpr bool reset(const ColVec<NXK, T>& x0);
```

The state is that of the design's model, as `state()` reports it: the input delay states are the inputs applied before the restart. A `RecursiveArrival` starts again from the design's covariance, as in `reset()`.

| Argument | Meaning |
| --- | --- |
| `x0` | The state of the design's model, as `state()` reports it. |

Returns: True when the estimator restarted. False, with nothing changed, for an entry that is not finite, and on an estimator that is not `valid()`.

- `reset(x0, P0);`: Restarts the estimator from a state and its covariance, on a design with a `RecursiveArrival`.

```cpp
constexpr bool reset(const ColVec<NXK, T>& x0, const Matrix<NXK, NXK, T>& P0);
```

Call it before the first step with the uncertainty of the first guess, or after an event that moved the state by an unknown amount. The covariance then propagates from there. It is taken with √ε of each diagonal entry added to it, or √ε of the largest against P∞ where the entry is 0, as the design takes its noise. The rows and columns of an `InputDelay`'s states are not read, since the inputs applied are known.

The function is absent on a design without a `RecursiveArrival`, whose arrival is weighted by P∞.

| Argument | Meaning |
| --- | --- |
| `x0` | The state of the design's model, as `state()` reports it. |
| `P0` | Its covariance. |

Returns: True when the estimator restarted. False, with nothing changed, on an estimator that is not `valid()`, for an x0 with an entry that is not finite, and for a P0 that is not finite, is not symmetric, does not factor, or is so large that its weight is lost in the rounding of what the first reading says (above about 1/ε of that reading's variance, 10⁷ in `float`, where it reads a mix of states).

- `reset();`: Restarts the estimator from its start: the design's `InitialEstimate`, or else 0 (the point, about one), and forgets the window, the last input, and the statuses.

```cpp
constexpr void reset();
```

A `RecursiveArrival` starts again from the design's covariance, as after construction: its `InitialCovariance`'s P₀, or else the steady-state one. `reset(x0)` restarts it elsewhere.

- `state_limits();`: Returns the limits on the listed states in force, as the design's option, with its list and softness. An end without a limit is ∓`max()`.

```cpp
constexpr design::StateLimits<NXC, T> state_limits() const;
```

- `disturbance_limits();`: Returns the limits on the disturbance estimate in force, in its units. An end without a limit is ∓`max()`.

```cpp
constexpr design::DisturbanceLimits<ND, T> disturbance_limits() const;
```

- `set_limits(opts...);`: Changes the limits given, from the next step, and keeps the others.

```cpp
template<typename... Opts>
    requires(sizeof...(Opts) > 0)
constexpr bool set_limits(const Opts&... opts);
```

It takes the options that the design takes, `StateLimits` and `DisturbanceLimits`: one or both, in any order. An end left out is unbounded. To move one end, change it on what the getter returns: `auto lim = mhe.state_limits(); lim.lower(0) = 0.1f;`. The `.states` and the `.softness` of a `StateLimits` are the design's, and the limits on the disturbance are hard. A limit that the design left out does not compile. `::Dense` takes one on the disturbance.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `opts` | The limits to change. |

Returns: True when they are in force. False, with nothing changed, for an end that is NaN or ±Inf, a lower end above its upper one, or a list or a softness other than the design's.

- `operating_point();`: Returns the operating point the estimator runs about: the plant's states, inputs, and outputs there.

```cpp
constexpr const design::OperatingPoint<NX, NU, NY, T>& operating_point() const;
```

- `set_operating_point(op);`: Moves the operating point of the estimator's model, with the estimate, the window, and the limits kept.

```cpp
template<size_t GX, size_t GU, size_t GY, typename U>
constexpr bool set_operating_point(const design::OperatingPoint<GX, GU, GY, U>& op);
```

The readings and the inputs from then on are about the new point. It is the plant's point, as `design::linearize` and `design::trim` hold it: the estimator places it on its own model, u in each input delay state, y in each late reading's, and 0 on the disturbance. `.x` or `.u` left out is 0. The estimator reads `.y`, so a point without it does not compile, and neither does a `.x` or a `.u` of another size than the plant's. The model stays the one the design linearized, and is then read at the new point.

The function is absent on a design without a point.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `op` | The new point, in any scalar. |

Returns: True when it is in force. False, with nothing changed, for an entry that is not finite.

- `set_gains(result);`: Installs another design of `design::mhe` with the same options, in any scalar, for a plant linearized or identified again at run time, or a noise tuned again.

```cpp
template<MHEShape Given, typename U>
constexpr bool set_gains(const design::MHEResult<Given, U>& result);
```

The design brings its model, its noise, the softness of its limits, its operating point, and the start that `reset()` returns to. The estimate, the readings and the inputs in the window, the last input, and the limits in force (`set_limits`) stay, and the next `update` fits the whole window on the new model: also the samples taken before the plant changed, for up to `NH` periods. The arrival's mean stays too, and with a `RecursiveArrival` its covariance, which goes on propagating on the new model; without one the design brings its steady-state covariance. An estimator that is not `valid()` starts on the design, its limits included.

The estimator is made anew beside the one that runs, so for the call the stack holds one more, `sizeof` this type. `Law<kRes, T>`, whose design is a constant of the type, has no `set_gains`: use its `::Tunable` or its `::Dense`.

```cpp
const auto design_at = [](const auto& plant) { return design::mhe<8>(plant, kTs, kNoise, kLimits); };
MHE estimator{design_at(plant_now())};
// when the plant has changed, and between ticks
if (!estimator.set_gains(design_at(plant_now()))) { … } // the last design still runs
```

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `result` | The design, from `design::mhe`. |

Returns: True when it is in force. False, with nothing changed, for a failed design, one with an entry that is not finite, one for another `sample_time()` than a running estimator's, one that limits other states, and one on whose model the covariance of a `RecursiveArrival` weighs nothing in this scalar.

- `sample_time();`: Returns the sample time of the design [s], or 0 on an estimator without one.

```cpp
constexpr T sample_time() const;
```

- `valid();`: Returns true when the estimator was built from a successful design.

```cpp
constexpr bool valid() const;
```

- `last_status();`: Returns whether the last update gave an estimate (`ok`), or gave none and the prediction stands: `refused`, and `last_qp_status()` says why, or `rejected` where the reading failed the `InnovationGate`.

```cpp
constexpr UpdateStatus last_status() const;
```

- `innovation();`: Returns the innovation of the last reading taken or rejected: the reading less the one the prediction gives, 0 before any. A refused reading leaves it as it was. Only a design with an `InnovationGate` has one.

```cpp
constexpr const ColVec<NY, T>& innovation() const;
```

- `nis();`: Returns the normalized innovation squared νᵀ S⁻¹ ν of the last reading taken or rejected, 0 before any.

```cpp
constexpr T nis() const;
```

S is the innovation covariance of a `KalmanFilter` that took the same readings, propagated from the covariance that the `RecursiveArrival` starts from. With no limit active, and a model and a noise that fit the plant, the NIS is χ² with NY degrees of freedom: its mean over many readings is NY. To read it and reject nothing, give the design a threshold that no reading passes, `InnovationGate{.max_nis = 1e30F}`.

- `log_likelihood();`: Returns the Gaussian log-likelihood of the last reading taken or rejected, −½(NIS + log det S + NY·log 2π), 0 before any reading.

```cpp
constexpr T log_likelihood() const;
```

- `last_qp_status();`: Returns the status of the last QP solve, or Refused for a reading given to an estimator that is not `valid()`.

```cpp
constexpr QPStatus last_qp_status() const;
```

- `last_iterations();`: Returns the iterations of the last QP solve.

```cpp
constexpr size_t last_iterations() const;
```

- `last_slack();`: Returns how far the last solve relaxed the soft limits: the slack ε, or 0 when none was relaxed.

```cpp
constexpr T last_slack() const;
```

A limit is exceeded by up to its softness times ε, in the state's units.

- `last_arrival_status();`: Returns whether the arrival cost took the last sample that left the window (`ok`) or refused a part of it (`refused`).

```cpp
constexpr UpdateStatus last_arrival_status() const;
```

It refuses an input or a reading that is not finite, a reading that the covariance update refuses, and a weight that is not finite or whose Hessian does not factor. See Arrival cost for what it then holds. Behind an `InnovationGate` it is what the gate made of that sample's reading, `rejected` for one it rejected.

- `arrival_covariance();`: Returns the covariance of the window's first state in the arrival cost: the steady-state one, or with a `RecursiveArrival` the propagated one.

```cpp
constexpr Matrix<NXW, NXW, T> arrival_covariance() const;
```

- `qp_solver();`: Returns the QP's solver, writable in place, with its settings and its warm start.

```cpp
constexpr auto& qp_solver();
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `Shape` | The design's sizes and parts (`MHEShape`), which `MHE estimator{res}` deduces: `step()` and `predict()` take [u; d], `Shape.nut()` entries, and `state()` gives `Shape.nxk()`. |
| `T` | Scalar type (default: float). |
| `Solver` | The QP solver, named without a size: the warm-started active set (the default), or another such as `MHE estimator{res, ADMMSolver{}}`, which the estimator sizes. |
| `Store` | Where the design lives: left out, in members. `Law<kRes, T>` of a `constexpr` design names its own, which holds the QP's data as constants of the type and the limits as members. |

## See also

- `design::mhe`, `KalmanFilter` for the unconstrained equivalent
