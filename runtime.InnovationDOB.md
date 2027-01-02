# InnovationDOB

Runs an innovation DOB, which estimates a disturbance from the error of your model's prediction and subtracts it from the command.

Header <damp/estimation/dob.hpp>, Category Kalman filters and observers

## Description

Each tick, predict the output with your own model, call `update` with the prediction and the reading, and pass the command through `compensate`:

```cpp
constexpr double kTs = 1e-3;
constexpr auto kDob = design::innovation_dob(
    {.bandwidth = 50.0, .leak_time = 2.0},
    kTs,
    design::DisturbanceLimits{.lower = -5.0, .upper = 5.0});

static constinit InnovationDOB dob{kDob.as<float>()}; // a failed design does not compile
// each tick, with y_model your model's prediction (d̂ in it) and y the reading, in the command's units:
dob.update(y_model, y);
u = dob.compensate(u_nominal);
```

The estimate, `disturbance_estimate()`, settles at the disturbance only when your prediction includes it. It is in the units of the innovation, and `compensate` subtracts it as it is: give the prediction and the reading in the command's units. For a motor's speed, $J \dot\omega = u + d$, the reading is $(J/T_s)\,\omega_k$ and the prediction $(J/T_s)\,\omega_{k-1} + u_{k-1} + \hat d$, both in N·m; `design::innovation_dob` shows that tick whole.

An update whose innovation is not finite is refused: the estimate stays as it was, and `last_status()` says so.

A failed design does not compile when constant-evaluated, and the error names its status. At run time `valid()` is false, every update is refused, and `compensate` returns the command as it is.

## Designs

| Design | What it does |
| --- | --- |
| `innovation_dob` | Designs an innovation disturbance observer, which estimates a disturbance from the error of a prediction you form with your own model, linear or not. |

## Construction

- `InnovationDOB();`: Constructs an observer with no design, which is not `valid()` until it is assigned one.

```cpp
constexpr InnovationDOB();
```

- `InnovationDOB(InnovationDOBResult<U> result);`: Constructs the observer from a design in another scalar.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr InnovationDOB(const design::InnovationDOBResult<U>& result);
```

- `InnovationDOB(InnovationDOBResult<T> result);`: Constructs the observer from its design, at an estimate of 0.

```cpp
constexpr InnovationDOB(const design::InnovationDOBResult<T>& result);
```

## Object functions

| Member | What it is |
| --- | --- |
| `update(y_predicted, y_measured)` | One sample: moves the estimate by a share of the innovation. |
| `compensate(u_nominal)` | The command less the estimate. |
| `disturbance_estimate()``innovation()` | The estimate d̂, and the last update's innovation after the deadband. |
| `gains()``set_gains(g)` | The bandwidth and the leak time in force (`design::InnovationDOBSpec`), changed at run time. |
| `disturbance_limits()``set_limits(opts...)` | The limits on the estimate, as the option `DisturbanceLimits`; changes them at run time. |
| `innovation_weight()``leak()``deadband()` | The share of the innovation an update takes, the share of the estimate it forgets, and the innovation below which it takes 0. |
| `sample_time()``valid()``last_status()``reset()` | The design's period; whether the design succeeded; whether the last update was taken; back to an estimate of 0. |

- `update(y_predicted, y_measured);`: Moves the estimate by a share of the innovation, then clamps it into its box.

```cpp
constexpr void update(T y_predicted, T y_measured);
```

It is refused, with the estimate unchanged, when the design failed or the innovation is not finite. `last_status()` says so.

| Argument | Meaning |
| --- | --- |
| `y_predicted` | Your model's prediction of the output, with the estimate in it. |
| `y_measured` | The reading. |

- `compensate(u_nominal);`: Returns the command less the estimate of the disturbance.

```cpp
constexpr T compensate(const T& u_nominal) const;
```

- `disturbance_estimate();`: Returns the estimate of the disturbance, d̂, which adds to the command, in the innovation's units.

```cpp
constexpr T disturbance_estimate() const;
```

- `innovation();`: Returns the last update's innovation y − ŷ, 0 inside the deadband (0 before any update).

```cpp
constexpr T innovation() const;
```

- `gains();`: Returns the bandwidth and the leak time in force.

```cpp
constexpr design::InnovationDOBSpec<T> gains() const;
```

- `set_gains(g);`: Changes the bandwidth and the leak time, with the estimate kept.

```cpp
constexpr bool set_gains(const design::InnovationDOBSpec<T>& g);
```

The share of the innovation and the leak per update are computed again at the design's Ts.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `g` | The new tuning, a `InnovationDOBSpec`. |

Returns: True when it is in force. False, with nothing changed, on an observer that is not `valid()` or for a tuning that `design::innovation_dob` would refuse.

- `set_gains(result);`: Installs another design, in any scalar, with the estimate and its box kept.

```cpp
template<typename U>
constexpr bool set_gains(const design::InnovationDOBResult<U>& result);
```

It takes the bandwidth, the leak time, and the deadband. On an observer that is not `valid()` it starts the observer, as the constructor does.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `result` | The design, at the same Ts. |

Returns: True when it is in force. False, with nothing changed, for a failed design, one for another `sample_time()`, or one that this scalar cannot hold.

- `disturbance_limits();`: Returns the limits on the estimate in force: the design's, or the last ones `set_limits` took. An end without a limit is ∓`max()`.

```cpp
constexpr design::DisturbanceLimits<1, T> disturbance_limits() const;
```

- `set_limits(opts...);`: Changes the limits on the estimate, and clamps the estimate into them at once.

```cpp
template<typename... Opts>
    requires(kHeld && sizeof...(Opts) > 0)
constexpr bool set_limits(const Opts&... opts);
```

It takes `DisturbanceLimits`, as the design does. An end left out is unbounded. Refused (false, nothing changed) for an end that is NaN or ±Inf, or a lower end above its upper one. A limit that the design of a `Law<kRes, T>::Tunable` left out does not compile, and `::Dense` takes it.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `opts` | The new limits. |

- `innovation_weight();`: Returns the share of the innovation that an update takes, which the bandwidth sets.

```cpp
constexpr T innovation_weight() const;
```

- `leak();`: Returns the share of the estimate that an update forgets, which the leak time sets (0: no leak).

```cpp
constexpr T leak() const;
```

- `deadband();`: Returns the deadband: an innovation smaller than it is taken as 0.

```cpp
constexpr T deadband() const;
```

- `reset();`: Sets the estimate and the innovation to 0, and forgets the last status.

```cpp
constexpr void reset();
```

- `valid();`: Returns true when the observer was built from a successful design.

```cpp
constexpr bool valid() const;
```

- `last_status();`: Returns whether the last update was taken (`ok`) or refused, with the estimate unchanged (`refused`).

```cpp
constexpr UpdateStatus last_status() const;
```

- `sample_time();`: Returns the period between updates that the design was made for [s].

```cpp
constexpr T sample_time() const;
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (default: float). |
| `Gains` | Where the gains and the limits are stored: `void` (the default) for members that `set_gains` and `set_limits` change. `Law<kRes, T>` names the type that holds them as constants. |

## Algorithm

With the innovation $\nu = y - \hat y$, taken as 0 inside the deadband, each update computes

$$
\hat d \leftarrow (1 - \text{leak})\,\hat d + w\,\nu, \qquad
   w = 1 - e^{-\omega_b T_s}, \qquad \text{leak} = 1 - e^{-T_s/\tau},
$$

then clamps $\hat d$ into its box. w is `innovation_weight()`.
