# FirstOrderPlantEstimator

Estimates a first-order plant's gain K and time constant τ online, from its output and input samples.

Header <damp/estimation/parameter_estimation.hpp>, Category Identification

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

- `FirstOrderPlantEstimator();`: An estimator with no design to run: not `valid()` until it is assigned one.

```cpp
constexpr FirstOrderPlantEstimator();
```

- `FirstOrderPlantEstimator(result);`: From a design result in another scalar: converts it with .as<T>() and builds from that.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr FirstOrderPlantEstimator(const design::FirstOrderPlantEstimatorResult<U>& result);
```

- `FirstOrderPlantEstimator(design);`: From its design. A failed one does not compile when constant-evaluated.

```cpp
constexpr FirstOrderPlantEstimator(const design::FirstOrderPlantEstimatorResult<T>& design);
```

## Object functions

- `update(y, u);`: Updates the estimate with one sample pair, the output measured and the input applied this tick.

```cpp
constexpr void update(T y, T u);
```

Refused (`last_status()`) on a failed design, for a y or a u that is not finite, or when the RLS refuses the update. A pair that is not finite is dropped, and the next one starts the regression again.

| Argument | Meaning |
| --- | --- |
| `y` | Output measured this tick. |
| `u` | Input applied this tick. |

- `pole();`: The discrete pole a of y_k = a·y_{k−1} + b·u_{k−1}, as the RLS estimates it, whether or not `valid()`.

```cpp
constexpr T pole() const;
```

- `steady_state_gain();`: The plant's steady-state gain K = b/(1 − a) [units of y per unit of u]; 0 when not `valid()`.

```cpp
constexpr T steady_state_gain() const;
```

It is an estimate of the plant's, not a gain of the estimator (`gains()`). Check `valid()` and `confidence()` before you use it.

- `time_constant();`: The plant's time constant τ = −Ts/ln a [s]; 0 when not `valid()`.

```cpp
constexpr T time_constant() const;
```

- `parameters();`: The pair {K, τ}, `steady_state_gain()` and `time_constant()`; zeros when not `valid()`.

```cpp
constexpr ColVec<2, T> parameters() const;
```

- `valid();`: True when the estimate is physically plausible: the design succeeded, an update has run, and the pole a is inside (0, 1).

```cpp
constexpr bool valid() const;
```

It does not say that the data excited the plant. Samples without information can leave it true after the first update, so check `confidence()` before you trust K and τ.

- `confidence();`: How far the data has shrunk the covariance, from 0 up to 1: scale/(scale + tr P).

```cpp
constexpr T confidence() const;
```

It stays near 0 until the plant is excited and rises as the data shrinks the covariance P. `scale` is the design's `confidence_scale`, the trace at which it reads 0.5. It orders estimates and is not a probability.

- `residual();`: The residual y − φᵀθ of the last update, which a `ParameterDriftMonitor` takes.

```cpp
constexpr T residual() const;
```

- `last_status();`: What the last update did with its pair: taken (the first one is only stored), or refused.

```cpp
constexpr UpdateStatus last_status() const;
```

- `gains();`: The RLS's memory τ and prior p₀ in force (`design::RLSGains`).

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
    requires kHeld
constexpr bool set_gains(const design::FirstOrderPlantEstimatorResult<U>& result);
```

The estimate, its covariance, the box, and the sample stored stay. It starts an estimator that has no design, as one built from it.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

Returns: false, nothing changed, for a failed design, one for another sample time, or one this scalar cannot hold

- `limits();`: The box the RLS projects θ = (a, b) into (`design::RLSLimits`).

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

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (float for embedded deployment). |
| `Gains` | Where the gains live: void, the default, for members, or the constants of a `constexpr` design's Law<kRes, T> (`detail::ConstantGainSet`). |

## Algorithm

Recursive least squares (`RLS`) runs on the exact ZOH-discrete form $y_k = a\, y_{k-1} + b\, u_{k-1}$, and the plant's parameters follow from it:

$$
\tau = -\frac{T_s}{\ln a}, \qquad K = \frac{b}{1 - a}.
$$
