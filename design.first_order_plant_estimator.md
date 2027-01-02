# design::first_order_plant_estimator

Designs an online grey-box estimator for a first-order plant $\tau \dot y + y = K u$.

Header <damp/identification/parameter_estimation.hpp>, Category Adaptive control

## Overview

The estimator runs recursive least squares on the exact ZOH-discrete form $y_k = a\, y_{k-1} + b\, u_{k-1}$, then extracts $\tau = -T_s / \ln a$ and $K = b / (1 - a)$ in physical units. It also reports whether the estimate is physically plausible, `valid()`, and how far the data has shrunk its covariance, `confidence()`. Deploy the result as `FirstOrderPlantEstimator estimator{res.as<float>()}` or `Law<kRes, float>`. Call `estimator.update(y, u)` each tick, and read `steady_state_gain()` and `time_constant()` once `valid()` is true and `confidence()` is above your threshold. `model()` gives both as the `FOPDT` that `design::pid` tunes on. The estimate has no dead time, so `L` is 0: tune with `design::SIMC` and a closed-loop time constant `.tau_c` you choose, and give the loop's delay as an `InputDelay`. Left out, `.tau_c` is that delay and the hold's half period, Ts/2, which is very fast where there is no delay. Where the plant has a dead time you know, of a whole number of samples, the fit needs the input as the plant feels it: `estimator.update(y, line.step(u))`, with `line` a `Delay` of that dead time, and the same `InputDelay` in the design. For a dead time you do not know, use a biased relay test with `AMIGO`, or `design::fit_fopdt` on a recorded step. `examples/estimation/fo_plant_inertia/` excites an axis with a `PRBS` and turns $K$ and $\tau$ into its inertia and friction.

## Example

```cpp
constexpr double kTs = 1e-3;
// A speed axis, τ ω̇ + ω = K i, at 1 kHz, remembering 2 s
constexpr auto kEst = design::first_order_plant_estimator({.memory = 2.0, .p0 = 1e4}, kTs);
static constinit FirstOrderPlantEstimator estimator{kEst.as<float>()}; // FirstOrderPlantEstimator<float>

// Each tick, with the current excited: the speed read and the current applied
void identify(float speed, float current) {
    estimator.update(speed, current);
}

// Once the data has shrunk the covariance, a PI tuned on the plant it found
void retune(PIDController<float>& pid) {
    if (estimator.valid() && estimator.confidence() > 0.9f) {
        (void)pid.set_gains(design::pid(estimator.model(), kTs, design::SIMC{.tau_c = 0.05f}));
    }
}
```

## Description

- `design::first_order_plant_estimator(spec, Ts, opts...);`: Designs an online estimator of a first-order plant's gain K and time constant τ from (y, u) sampled every Ts.

```cpp
template<typename T, typename... Opts>
    requires damp::floating_point<T>
constexpr FirstOrderPlantEstimatorResult<T> design::first_order_plant_estimator(
    const FirstOrderPlantEstimatorSpec<T>& spec,
    T Ts,
    const Opts&... opts);
```

The design is `design::rls<2>` on `θ = (a, b)`, with the config's memory and prior covariance, and the covariance trace at which `confidence()` reads 0.5. The plant must be excited to be identified. A constant input at steady state carries no information, so the covariance stays large and `confidence()` stays low.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `FirstOrderPlantEstimatorSpec<T>` | RLS memory, prior covariance scale, and confidence scale. |
| `Ts` | `T` | Sample period [s], finite and positive. |
| `opts` | `Opts...` | Trailing options, under Options, applied to θ = (a, b). |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Estimator

- `InitialEstimate`: Starts a recursive estimator from the estimate given, one entry per state or parameter.

#### On design::first_order_plant_estimator

The estimate `θ = (a, b)` starts from, as in `design::rls`. From a nameplate τ₀ and K₀, give a = exp(−Ts/τ₀) and b = K₀·(1 − a).

Read more about InitialEstimate →

### Limits

- `ParameterLimits`: Keeps an estimator's parameters θ inside bounds, one pair per parameter, after each update.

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

#### Functions

- `as<U>();`: Returns the same design in another scalar; refused as its RLS's is (`RLSResult::as`).

```cpp
template<typename U>
constexpr FirstOrderPlantEstimatorResult<damp::remove_const_t<U>> as() const;
```

The result runs as `FirstOrderPlantEstimator`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | `design::rls` refuses the tuning or an option (`memory` or `p0` is out of its domain, `ParameterLimits` is not a box, or an `InitialEstimate` entry is not finite), or `confidence_scale` is not finite and positive. |

## Compare with MATLAB®

Compare with MATLAB®'s recursiveARX: this is its first-order ARX model, yₖ = a·yₖ₋₁ + b·uₖ₋₁, with K and τ extracted from a and b.

## References

- "System Identification: Theory for the User" (Ljung, 1999), ch. 11: recursive estimation

## Examples

fo_plant_inertia

Online J and b — the nameplate, the estimator and the excitation the firmware deploys (single source of truth)
