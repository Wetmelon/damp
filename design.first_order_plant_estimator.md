# design::first_order_plant_estimator

Designs an online grey-box estimator for a first-order plant $\tau \dot y + y = K u$. The estimator runs recursive least squares on the exact ZOH-discrete form $y_k = a\, y_{k-1} + b\, u_{k-1}$, then extracts $\tau = -T_s / \ln a$ and $K = b / (1 - a)$ in physical units. It also reports whether the estimate is physically plausible, `valid()`, and how far the data has shrunk its covariance, `confidence()`. Deploy the result as `FirstOrderPlantEstimator estimator{res.as<float>()}` or `Law<kRes, float>`. Call `estimator.update(y, u)` each tick, and read `steady_state_gain()` and `time_constant()` once `valid()` is true and `confidence()` is above your threshold.

Header <damp/estimation/parameter_estimation.hpp>, Category Identification

## Description

- `design::first_order_plant_estimator(config, Ts, opts...);`: Designs an online estimator of a first-order plant's gain K and time constant τ from (y, u) sampled every Ts.

```cpp
template<typename T, typename... Opts>
    requires damp::floating_point<T>
constexpr FirstOrderPlantEstimatorResult<T> design::first_order_plant_estimator(
    const FirstOrderPlantEstimatorConfig<T>& config,
    T Ts,
    const Opts&... opts);
```

The design is `design::rls<2>` on `θ = (a, b)`, with the config's memory and prior covariance, and the covariance trace at which `confidence()` reads 0.5. The plant must be excited to be identified. A constant input at steady state carries no information, so the covariance stays large and `confidence()` stays low.

```cpp
constexpr double kTs = 1e-3;
// First-order plant (e.g., velocity axis: tau*omega' + omega = K*tau_em), at 1 kHz, 2 s memory:
constexpr auto kEst = design::first_order_plant_estimator({.memory = 2.0, .p0 = 1e4}, kTs);
static constinit FirstOrderPlantEstimator estimator{kEst.as<float>()}; // FirstOrderPlantEstimator<float>
// each tick: estimator.update(y, u);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `config` | `FirstOrderPlantEstimatorConfig<T>` | RLS memory, prior covariance scale, and confidence scale. |
| `Ts` | `T` | Sample period [s], finite and positive. |
| `opts` | `Opts...` | Trailing options, under Options, applied to θ = (a, b). |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Estimator

- `InitialEstimate`: Starts a recursive estimator from the estimate given, one entry per state or parameter.

#### On design::first_order_plant_estimator

The estimate `θ = (a, b)` starts from, as in `design::rls`. From a nameplate τ₀ and K₀, give a = e^{−Ts/τ₀} and b = K₀·(1 − a).

Read more about InitialEstimate →

### Limits

- `ParameterLimits`: Projects a recursive least-squares parameter estimate θ into element-wise bounds after each update.

#### On design::first_order_plant_estimator

The box on `θ = (a, b)`, as in `design::rls`. Use it to keep the discrete pole `a` inside (0, 1), for example.

Read more about ParameterLimits →

## Output arguments

Design result (`FirstOrderPlantEstimatorResult`) holding the two-parameter RLS design and confidence scale.

| Member | Meaning |
| --- | --- |
| `rls` | Two-parameter RLS design on θ = (a, b) at sample period Ts. |
| `confidence_scale` | Covariance trace at which `confidence()` equals 0.5. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

The result runs as `FirstOrderPlantEstimator`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | `design::rls` refuses the tuning or an option (`memory` or `p0` is out of its domain, `ParameterLimits` is not a box, or an `InitialEstimate` entry is not finite), or `confidence_scale` is not finite and positive. |

## Compare with MATLAB®

Compare with MATLAB®'s Recursive Polynomial Model Estimator refit to physical parameterizations, and Simulink®'s inertia-estimation blocks.

## References

- "System Identification: Theory for the User" (Ljung, 1999), ch. 11: recursive estimation
