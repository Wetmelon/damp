# FirstOrderPlantEstimator

Estimates a first-order plant's gain K and time constant τ online, from its output and input samples.

Header <damp/estimation/parameter_estimation.hpp>, Category Identification and adaptation

## Description

The plant is $\tau \dot y + y = K u$: a speed loop, a thermal path, a hydraulic flow, or an RC stage. Call `update(y, u)` every tick with the output measured and the input applied. Read `steady_state_gain()` and `time_constant()` once `valid()` is true and `confidence()` is above your threshold.

```cpp
constexpr double kTs = 1e-3;
constexpr auto kEst = design::first_order_plant_estimator({.memory = 2.0, .p0 = 1e4}, kTs);
static constinit FirstOrderPlantEstimator estimator{kEst.as<float>()}; // FirstOrderPlantEstimator<float>
// each tick: estimator.update(y, u);
// if (estimator.valid() && estimator.confidence() > 0.9f): K = estimator.steady_state_gain(); tau = estimator.time_constant();
```

The plant must be excited to be identified. A constant input at steady state carries no information, so the covariance stays large and `confidence()` stays low. Drive the plant with a `PRBS` or a `Chirp` while you commission it.

A failed design does not compile when constant-evaluated. At run time `valid()` is false and every update is refused. `gains()`, `set_gains()`, `limits()`, and `set_limits()` are those of its recursive least squares, on θ = (a, b).

## Designs

| Design | What it does |
| --- | --- |
| `first_order_plant_estimator` | Designs an online grey-box estimator for a first-order plant $\tau \dot y + y = K u$. |

## Construction

- `FirstOrderPlantEstimator();`: Constructs an estimator with no design to run: not `valid()` until it is assigned one.

```cpp
constexpr FirstOrderPlantEstimator();
```

- `FirstOrderPlantEstimator(result);`: Constructs the estimator from a design in another scalar, converted with `.as<T>()`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr FirstOrderPlantEstimator(const design::FirstOrderPlantEstimatorResult<U>& result);
```

- `FirstOrderPlantEstimator(design);`: Constructs the estimator from its design: a failed one does not compile when constant-evaluated.

```cpp
constexpr FirstOrderPlantEstimator(const design::FirstOrderPlantEstimatorResult<T>& design);
```

## Object functions

| Member | What it is |
| --- | --- |
| `update(y, u)` | One sample: the output measured and the input applied this tick. |
| `steady_state_gain(), time_constant(), parameters()` | The plant's K and τ [s], and the pair {K, τ}; 0 when not `valid()`. |
| `model()` | The plant as the `FOPDT{.K, .L = 0, .tau}` that `design::pid` tunes on. |
| `pole()` | The discrete pole a of the regression, whether or not `valid()`. |
| `valid(), confidence()` | Whether the estimate is physically plausible; how far the data has shrunk the covariance, 0 to 1. |
| `residual()` | The last update's prediction error, for a `ParameterDriftMonitor`. |
| `gains(), set_gains(g), set_gains(res), limits(), set_limits(lim)` | Those of its RLS on θ = (a, b). |
| `last_status(), reset()` | What the last update did; back to the design's θ₀. |

### Declarations

- `update(y, u);`: Updates the estimate with one sample pair, the output measured and the input applied this tick.

```cpp
constexpr void update(T y, T u);
```

Refused (`last_status()`) on a failed design, for a y or a u that is not finite, or when the RLS refuses the update. A pair that is not finite is dropped, and the next one starts the regression again.

| Argument | Meaning |
| --- | --- |
| `y` | Output measured this tick. |
| `u` | Input applied this tick. |

- `pole();`: Returns the discrete pole a of yₖ = a·yₖ₋₁ + b·uₖ₋₁, as the RLS estimates it, whether or not `valid()`.

```cpp
constexpr T pole() const;
```

- `steady_state_gain();`: Returns the plant's steady-state gain K = b/(1 − a) [units of y per unit of u]; 0 when not `valid()`.

```cpp
constexpr T steady_state_gain() const;
```

It is an estimate of the plant's, not a gain of the estimator (`gains()`). Check `valid()` and `confidence()` before you use it.

- `time_constant();`: Returns the plant's time constant τ = −Ts/ln a [s]; 0 when not `valid()`.

```cpp
constexpr T time_constant() const;
```

- `parameters();`: Returns the pair {K, τ}, `steady_state_gain()` and `time_constant()`; zeros when not `valid()`.

```cpp
constexpr ColVec<2, T> parameters() const;
```

- `model();`: Returns the plant as the model `design::pid` tunes on, `FOPDT{.K, .L = 0, .tau}`; K = 0 when not `valid()`, which `design::pid` refuses.

```cpp
constexpr design::FOPDT<T> model() const;
```

The estimate has no dead time, so `L` is 0: give `design::SIMC` a `.tau_c`, and the loop's delay as an `InputDelay`. Check `confidence()` before you tune on it.

```cpp
if (estimator.valid() && estimator.confidence() > 0.9f) {
    const auto res = design::pid(estimator.model(), kTs, design::SIMC{.tau_c = 0.05f});
}
```

- `valid();`: Returns true when the estimate is physically plausible: the design succeeded, an update has run, and the pole a is inside (0, 1).

```cpp
constexpr bool valid() const;
```

It does not say that the data excited the plant. Samples without information can leave it true after the first update, so check `confidence()` before you trust K and τ.

- `confidence();`: How far the data has shrunk the covariance, from 0 up to 1: scale/(scale + tr P).

```cpp
constexpr T confidence() const;
```

It stays near 0 until the plant is excited and rises as the data shrinks the covariance P. `scale` is the design's `confidence_scale`, the trace at which it reads 0.5. It orders estimates and is not a probability.

- `residual();`: Returns the residual y − φᵀθ of the last update, which a `ParameterDriftMonitor` takes.

```cpp
constexpr T residual() const;
```

- `last_status();`: Returns what the last update did with its pair: taken (the first one is only stored), or refused.

```cpp
constexpr UpdateStatus last_status() const;
```

- `gains();`: Returns the RLS's memory τ and prior p₀ in force (`design::RLSGains`).

```cpp
constexpr design::RLSGains<T> gains() const;
```

- `set_gains(g);`: Retunes the RLS's memory τ and prior p₀, as `RLS::set_gains`: false, nothing changed, for one it refuses.

```cpp
constexpr bool set_gains(const design::RLSGains<T>& g);
```

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `set_gains(result);`: Installs another design, in any scalar: its RLS's, as `RLS::set_gains(res)`, and its confidence scale.

```cpp
template<typename U>
constexpr bool set_gains(const design::FirstOrderPlantEstimatorResult<U>& result);
```

The estimate, its covariance, the box, and the sample stored stay. It starts an estimator that has no design, as one built from it.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

Returns: false, nothing changed, for a failed design, one for another sample time, or one this scalar cannot hold.

- `limits();`: Returns the box the RLS projects θ = (a, b) into (`design::RLSLimits`).

```cpp
constexpr design::RLSLimits<2, T> limits() const;
```

- `set_limits(lim);`: Moves the box on θ = (a, b), as `RLS::set_limits`: false, nothing changed, for one that is not a box.

```cpp
constexpr bool set_limits(const design::RLSLimits<2, T>& lim);
```

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `reset();`: Restarts the RLS from the design's θ₀ and p₀·I, and drops the sample stored.

```cpp
constexpr void reset();
```

## Returned types

### `RLSLimits`

Runtime limits of a recursive least-squares estimator: the projection box applied to θ.

Read the limits, change them, and set them back: `auto l = rls.limits(); l.parameters.upper(0) = ...; rls.set_limits(l);`. The design's result holds the box the runtime starts with in the same struct (`RLSResult::limits`).

| Field | Type | Meaning |
| --- | --- | --- |
| `parameters` | `Bounds<NP, T>` | Projection box applied to θ after each update (from `ParameterLimits`; unbounded by default). |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (float for embedded deployment). |
| `Gains` | Where the gains live: void, the default, for members; `Law<kRes, T>` names the constants of a `constexpr` design here. |

## Algorithm

Recursive least squares (`RLS`) runs on the exact ZOH-discrete form $y_k = a\, y_{k-1} + b\, u_{k-1}$, and the plant's parameters follow from it:

$$
\tau = -\frac{T_s}{\ln a}, \qquad K = \frac{b}{1 - a}.
$$
