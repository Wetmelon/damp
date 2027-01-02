# design::rls

Designs a recursive least squares (RLS) estimator for a linear-in-parameters regression $y = \phi^\top \theta + e$ with `NP` parameters.

Header <damp/identification/rls.hpp>, Category System identification

## Overview

`NP = 1` is the scalar case, where a `ColVec<1, T>` regressor converts from `T`. You give the forgetting as a memory time constant $\tau$ in seconds, and each update weights the past by $\lambda = e^{-T_s/\tau}$. The same $\tau$ is then the same memory at any sample rate. If you leave `memory` out, $\lambda = 1$ and the estimator never forgets. Deploy the result as `RLS<NP, float> rls{res}` or `Law<kRes, float>`, and call `update(phi, y)` once per sample. A complex regression $y = \phi^{\mathsf{H}} \theta$ runs on a real design converted, `RLS<NP, damp::complex<float>> rls{res}`, which does not project its estimate.

## Example

```cpp
constexpr double kTs = 1e-3;
constexpr auto kRls = design::rls<2>({.memory = 0.5, .p0 = 1e4}, kTs, design::InitialEstimate{{2.0, 0.1}});
static constinit RLS<2, float> rls{kRls}; // a failed design does not compile
// each sample: rls.update(phi, y);
```

## Description

- `design::rls<NP>(gains, Ts, opts...);`: Designs a recursive least squares estimator for NP parameters, updated every Ts.

```cpp
template<size_t NP, typename T, typename... Opts>
    requires damp::floating_point<T>
constexpr RLSResult<NP, T> design::rls(const RLSGains<T>& gains, T Ts, const Opts&... opts);
```

The design computes λ from `memory` and checks the tuning at `Ts`. The estimate starts from the `InitialEstimate` (0 if omitted) with covariance `p0 * I`, and each update projects it into the `ParameterLimits` (unbounded if omitted).

Persistent excitation (PE) is the caller's responsibility. Without a sufficiently rich regressor `φ`, the covariance stays large, and `valid()` alone says nothing about the estimate's accuracy. Read its trace from `state().covariance` before you act on `θ`: it falls from `NP * p0` as the data excites the parameters. An `AdaptationGate` turns that into a decision.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `NP` | template argument, `size_t` | Number of estimated parameters (≥ 1). |
| `gains` | `RLSGains<T>` | Memory time constant τ and initial covariance scale p₀. |
| `Ts` | `T` | Update sample period [s], finite and positive. |
| `opts` | `Opts...` | Trailing options, under Options (sized to NP). |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Estimator

- `InitialEstimate`: Starts a recursive estimator from the estimate given, one entry per state or parameter.

#### On design::rls

The estimate `θ₀` the runtime starts from and `reset()` returns to, projected into the `ParameterLimits`. Use it to start from nameplate values. `p0` then sets how far the data may move the estimate from them.

Read more about InitialEstimate →

### Limits

- `ParameterLimits`: Keeps an estimator's parameters θ inside bounds, one pair per parameter, after each update.

#### On design::rls

The box `θ` is projected into after each update. The initial `θ₀` is projected into it too. A complex `RLS` projects nothing and has no `parameter_limits()`.

Read more about ParameterLimits →

## Output arguments

Design result (`RLSResult`) holding λ, θ₀, limits, and status.

| Member | Meaning |
| --- | --- |
| `gains` | Memory time constant τ and initial covariance scale p₀. |
| `lambda` | Per-sample forgetting factor λ = exp(−Ts/τ) (1 means no forgetting). |
| `Ts` | Update sample period [s]. |
| `theta0` | Initial parameter estimate θ₀ (from `InitialEstimate`, projected into limits; 0 if omitted). |
| `limits` | Parameter projection box (from `ParameterLimits`; unbounded if omitted). |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

#### Functions

- `as<U>();`: Returns the same design in another scalar; refused with `invalid_parameter` when its tuning does not run in it (`rls_tuning_valid`: NP·p₀/λ past a narrower scalar's range).

```cpp
template<typename U>
constexpr RLSResult<NP, damp::remove_const_t<U>> as() const;
```

The result runs as `RLS`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | `memory` or `p0` is not finite and positive, `memory` is so short that `λ` underflows (to 0 or the subnormals) or `NP * p0 / λ` overflows, `ParameterLimits` is not a box (an end is NaN or ±Inf, or a lower end is above its upper one), or `InitialEstimate` has an entry that is not finite. |

## Algorithm

Each update computes the gain `k`, moves `θ` by `k` times the residual, projects it into the box, and updates the covariance `P`, which stays symmetric:

$$
k = \frac{P\phi}{\lambda + \phi^\top P \phi}, \qquad
   \theta \leftarrow \theta + k\,(y - \phi^\top \theta), \qquad
   P \leftarrow \frac{P - k \phi^\top P}{\lambda} .
$$

Forgetting divides `P` by λ on every sample, so without persistent excitation `P` would grow without bound (estimator windup). The update therefore caps the covariance at its prior, tr P ≤ NP·p₀, by rescaling `P` uniformly (the bounded-trace algorithm).

The runtime carries a square root `S` of the covariance, `P = S Sᵀ`, updated in Potter's form. At rest the excited direction's variance falls orders of magnitude below the other's, more than a `float` `P` resolves, and `P` updated itself would lose its sign there. `S Sᵀ` cannot.

## Compare with MATLAB®

Compare with MATLAB®'s recursiveLS(NP, θ₀, 'ForgettingFactor', λ, 'InitialParameterCovariance', p₀). Its λ is given per sample, where this one is computed from the memory, λ = exp(−Ts/τ).

## References

- "System Identification: Theory for the User" (Ljung, 1999), §11.2
- "Factorization Methods for Discrete Sequential Estimation" (Bierman, 1977), §V (Potter's square root)
