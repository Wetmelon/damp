# DOB

Runs a first-order disturbance observer, which estimates a disturbance from the error of your model's prediction and subtracts it from the command.

Header <damp/estimation/dob.hpp>, Category Estimation

## Description

Each tick, predict the output with your own model, call `update` with the prediction and the reading, and pass the command through `compensate`:

```cpp
constexpr double kTs = 1e-3;
constexpr auto kDob = design::dob({.bandwidth = 50.0, .leak_time = 2.0}, kTs, design::DisturbanceLimits{.lower = {-5.0}, .upper = {5.0}});
static constinit DOB dob{kDob.as<float>()}; // a failed design does not compile
// each tick:
dob.update(y_model, y);
u = dob.compensate(u_nominal);
```

The estimate, `state().disturbance_hat`, settles at the disturbance only when your prediction includes it. It is in the units of the innovation, and `compensate` subtracts it as it is: give the prediction and the reading in the command's units.

An update whose innovation is not finite is refused: the estimate stays as it was, and `last_status()` says so.

A failed design does not compile when constant-evaluated, and the error names its status. At run time `valid()` is false, every update is refused, and `compensate` returns the command as it is.

## Designs

| Design | What it does |
| --- | --- |
| `dob` | Designs a first-order disturbance observer (DOB), which estimates a disturbance from the error of your own model's prediction. |

## Construction

- `DOB();`: Constructs an observer with no design, which is not `valid()` until it is assigned one.

```cpp
constexpr DOB();
```

- `DOB(result);`: Constructs the observer from a design in another scalar.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr DOB(const design::DOBResult<U>& result);
```

- `DOB(design);`: Constructs the observer from its design, at an estimate of 0.

```cpp
constexpr DOB(const design::DOBResult<T>& design);
```

## Object functions

| Member | What it is |
| --- | --- |
| `update(y_predicted, y_measured)` | One sample: moves the estimate by a share of the innovation. |
| `compensate(u_nominal)` | The command less the estimate. |
| `state()` | The estimate, the last innovation, and whether an update was taken. |
| `gains(), set_gains(g)` | The bandwidth and the leak time in force (`design::DOBSpec`), changed at run time. |
| `limits(), set_limits(lim)` | The box that the estimate is clamped into (`design::DOBLimits`), changed at run time. |
| `innovation_weight(), leak(), deadband()` | The share of the innovation an update takes, the share of the estimate it forgets, and the innovation below which it takes 0. |
| `sample_time(), valid(), last_status(), reset()` | The design's period; whether the design succeeded; whether the last update was taken; back to an estimate of 0. |

### Declarations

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

- `reset();`: Sets the estimate and the innovation to 0, and forgets the last status.

```cpp
constexpr void reset();
```

- `gains();`: Returns the bandwidth and the leak time in force.

```cpp
constexpr design::DOBSpec<T> gains() const;
```

- `set_gains(g);`: Changes the bandwidth and the leak time, with the estimate kept.

```cpp
constexpr bool set_gains(const design::DOBSpec<T>& g);
```

The share of the innovation and the leak per update are computed again at the design's Ts.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `g` | The new tuning, a `DOBSpec`. |

Returns: True when it is in force. False, with nothing changed, on an observer that is not `valid()` or for a tuning that `design::dob` would refuse.

- `set_gains(result);`: Installs another design, in any scalar, with the estimate and its box kept.

```cpp
template<typename U>
    requires kHeld
constexpr bool set_gains(const design::DOBResult<U>& result);
```

It takes the bandwidth, the leak time, and the deadband. On an observer that is not `valid()` it starts the observer, as the constructor does.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `result` | The design, at the same Ts. |

Returns: True when it is in force. False, with nothing changed, for a failed design, one for another `sample_time()`, or one that this scalar cannot hold.

- `limits();`: Returns the box that the estimate is clamped into.

```cpp
constexpr design::DOBLimits<T> limits() const;
```

- `set_limits(lim);`: Changes the box that the estimate is clamped into, and clamps the estimate into it at once.

```cpp
constexpr bool set_limits(const design::DOBLimits<T>& lim);
```

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `lim` | The new box, a `DOBLimits`. |

Returns: True when it is in force. False, with nothing changed, for an end that is NaN or ±Inf or a lower end above its upper one, and, on a `constexpr` design's `::Tunable`, for a limit that its design left out.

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

- `sample_time();`: Returns the period between updates that the design was made for [s].

```cpp
constexpr T sample_time() const;
```

- `state();`: Returns the estimate, the last innovation, and whether an update was taken, as a `DOBState`.

```cpp
constexpr auto& state() const;
```

- `valid();`: Returns true when the observer was built from a successful design.

```cpp
constexpr bool valid() const;
```

- `last_status();`: Returns whether the last update was taken (`ok`) or refused, with the estimate unchanged (`refused`).

```cpp
constexpr UpdateStatus last_status() const;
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
