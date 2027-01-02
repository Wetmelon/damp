# PlantParameterEstimator

Runs the estimator of `design::parameter_estimator`: a plant's physical parameters, and its state, from the input applied and the readings.

Header <damp/identification/parameter_estimator.hpp>, Category Adaptive control

## Description

Each tick, `update(y)` takes the reading, and `predict(u)` the input that the plant holds until the next one, or `step(y, u)` does both, as the Kalman filters order them. `parameters()` is the estimate, for a `design::adaptive` law's `set_plant(plant)` once an `AdaptationGate` allows it.

```cpp
static constexpr auto kFit = design::parameter_estimator(cart, kNominal, kTs, design::KalmanNoise{.Q = diag(0.0, 1e-3), .R = 1e-8});
static constinit Law<kFit, float> fit; // or PlantParameterEstimator fit{kFit.as<float>()};

void tick(float y, float u) {
    fit.update(y);   // the reading
    fit.predict(u);  // the force held to the next one
    if (fit.confidence() > 0.9F) { mass = fit.parameters()[0]; }
}
```

A design with a disturbance model estimates the load beside them, `disturbance_estimate()`.

A reading that is not finite is refused (`last_status()`), and the parameters stay while the state moves on with the next `predict`. `valid()` is false on a failed design, and after a prediction that is not finite, until a `reset()`.

It has no `set_gains`, as the other filters that are built on a noise have none: assign another estimator to change its noise or its walk.

#### Cost

Each tick calls your model function 7 + 4·NP times: 5 + 2·NP times in `predict` and 2 + 2·NP in `update`. The rest is the `ExtendedKalmanFilter`'s work on NX + NP states, and one more per disturbance. `Law<kFit, T>` holds its numbers in RAM, as the filter does, and so do its `::Tunable` and `::Dense`. A `Law` holds a box, and has a clamp, only for a `ParameterLimits` or a `DisturbanceLimits` that its design has.

## Designs

| Design | What it does |
| --- | --- |
| `parameter_estimator` | Estimates a plant's masses, frictions, and other physical parameters while its loop runs, and the plant's state with them. |

## Construction

- `PlantParameterEstimator();`: Constructs an estimator with no design to run: not `valid()` until it is assigned one.

```cpp
constexpr PlantParameterEstimator();
```

- `PlantParameterEstimator(ParameterEstimatorResult<U, NP, F> result);`: Constructs the estimator from a design in another scalar, converted with `.as<T>()`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr PlantParameterEstimator(const design::ParameterEstimatorResult<U, NP, F>& result);
```

- `PlantParameterEstimator(ParameterEstimatorResult<T, NP, F> result);`: Constructs the estimator from its design: a failed one does not compile when constant-evaluated, and at run time leaves it not `valid()`.

```cpp
constexpr PlantParameterEstimator(const design::ParameterEstimatorResult<T, NP, F>& result);
```

## Object functions

- `predict(u);`: Moves the estimate over one period with the input `u`, which the plant holds to the next reading.

```cpp
constexpr void predict(const ColVec<NU, T>& u);
```

The parameters stay, and their covariance grows by their walk. A u that is not finite leaves the estimator not `valid()` until a `reset()`, as the `ExtendedKalmanFilter`'s.

- `update(y);`: Corrects the state and the parameters with a reading, and clamps the parameters into their limits.

```cpp
constexpr void update(const ColVec<NY, T>& y);
```

A refused reading changes nothing, and `last_status()` says so.

| Argument | Meaning |
| --- | --- |
| `y` | The reading, one entry per output: C·x + D·u at the input of the last `predict`. |

- `update(y, gate);`: Corrects the estimate with a reading unless its NIS passes the gate's threshold: `last_status()` is then `rejected`, and nothing changes.

```cpp
constexpr void update(const ColVec<NY, T>& y, const design::InnovationGate<T>& gate);
```

- `step(y, u);`: Runs one tick: `predict(u)` with the input applied over the period before the reading, then `update(y)`.

```cpp
constexpr ColVec<NP, T> step(const ColVec<NY, T>& y, const ColVec<NU, T>& u);
```

Returns: The parameters, as `parameters()` gives them.

- `step(y, u, gate);`: Runs one tick with the reading behind a gate: `predict(u)`, then `update(y, gate)`.

```cpp
constexpr ColVec<NP, T> step(const ColVec<NY, T>& y,
                             const ColVec<NU, T>& u,
                             const design::InnovationGate<T>& gate);
```

- `parameters();`: Returns the estimate of the parameters, inside their limits, in the units of the nominal ones.

```cpp
constexpr ColVec<NP, T> parameters() const;
```

- `state_estimate();`: Returns the estimate of the plant's state.

```cpp
constexpr ColVec<NX, T> state_estimate() const;
```

- `disturbance_estimate();`: Returns the estimate of a disturbance model's d: a number for one disturbance, else a `ColVec`.

```cpp
constexpr auto disturbance_estimate() const;
```

With an `InputDisturbance` it is in the units of u and adds to u.

- `state();`: Returns the whole estimate: the plant's state, the disturbances of a disturbance model, and then the parameters.

```cpp
constexpr const ColVec<NZ, T>& state() const;
```

- `parameter_covariance();`: Returns the covariance of the parameters' error, in their units squared.

```cpp
constexpr Matrix<NP, NP, T> parameter_covariance() const;
```

- `covariance();`: Returns the covariance of the whole estimate's error, in the order of `state()`.

```cpp
constexpr Matrix<NZ, NZ, T> covariance() const;
```

- `confidence();`: Returns how far the data has shrunk the parameters' covariance, from 0 up to 1, for an `AdaptationGate`.

```cpp
constexpr T confidence() const;
```

It is 10⁻²/(10⁻² + Σᵢ σᵢ²/sᵢ²), with σᵢ a parameter's 1σ and sᵢ its size, the larger of its nominal value and of its 1σ at the start: `FirstOrderPlantEstimator::confidence()` on parameters of any units. It reads 0.5 where they are known to 10 % of their sizes, all together, 0.8 at 5 %, and 0.99 at 1 %. It takes the model as true, so a parameter that a load has biased reads as well known as a right one.

- `valid();`: Returns true when the estimator runs: its design succeeded, and every `predict` since the last reset gave a finite state. It does not say that the data has shown the parameters: see `confidence()`.

```cpp
constexpr bool valid() const;
```

- `last_status();`: Returns whether the last update took its reading (`ok`), refused it (`refused`), or its gate rejected it (`rejected`).

```cpp
constexpr UpdateStatus last_status() const;
```

- `nis();`: Returns the normalized innovation squared of the last reading taken or rejected: NY on average where the model and the noise are right.

```cpp
constexpr T nis() const;
```

- `sample_time();`: Returns the period between ticks that it was designed for [s].

```cpp
constexpr T sample_time() const;
```

- `reset();`: Restarts from the design's start, the nominal parameters and the `InitialEstimate`, with its covariance.

```cpp
constexpr void reset();
```

- `reset(z0);`: Restarts from an estimate, with the covariance of the design's start.

```cpp
constexpr bool reset(const ColVec<NZ, T>& z0);
```

| Argument | Meaning |
| --- | --- |
| `z0` | The plant's state, the disturbances of a disturbance model, and then the parameters, as `state()` gives them. The parameters and the disturbances are clamped into their limits. |

Returns: True when it restarted. False, with nothing changed, for an entry that is not finite, or on a failed design.

- `reset(z0, P0);`: Restarts from an estimate and its covariance.

```cpp
constexpr bool reset(const ColVec<NZ, T>& z0, const Matrix<NZ, NZ, T>& P0);
```

| Argument | Meaning |
| --- | --- |
| `z0` | The estimate, as `reset(z0)` takes it. |
| `P0` | The covariance of its error, positive semidefinite, in the order of `state()`. |

Returns: True when it restarted. False, with nothing changed, for an entry that is not finite or a P0 that is not a covariance.

- `set_state(z);`: Overwrites the estimate, with the covariance and the last input kept.

```cpp
constexpr bool set_state(const ColVec<NZ, T>& z);
```

| Argument | Meaning |
| --- | --- |
| `z` | The estimate, as `reset(z0)` takes it. |

Returns: True when it is in force. False, with nothing changed, for an entry that is not finite.

- `parameter_limits();`: Returns the limits on the parameters in force: the design's, or the last ones `set_limits` took. An end without a limit is ∓`max()`.

```cpp
constexpr design::ParameterLimits<NP, T> parameter_limits() const;
```

- `disturbance_limits();`: Returns the limits on the disturbance estimate in force, as `parameter_limits()` those on the parameters.

```cpp
constexpr design::DisturbanceLimits<ND, T> disturbance_limits() const;
```

- `set_limits(opts...);`: Changes the limits, from the next reading taken (the estimate is not moved now).

```cpp
template<typename... Opts>
    requires(sizeof...(Opts) > 0)
constexpr bool set_limits(const Opts&... opts);
```

It takes `ParameterLimits` and, with a disturbance model, `DisturbanceLimits`, one or both, as the design does, and keeps the kind left out. An end left out is unbounded. Refused (false, nothing changed) for an end that is NaN or ±Inf, or a lower end above its upper one. A limit that the design of a `Law` left out does not compile, and `::Dense` takes it.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `opts` | The new limits. |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type, float or double. |
| `NP` | The parameters. |
| `F` | The model function's type, with a disturbance model's states put on it where the design has one. |
| `Parts` | Whether it holds a box on the parameters, and one on the disturbances. |

## See also

- `design::parameter_estimator`
