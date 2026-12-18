# RLS

Runs a recursive least-squares estimator, which fits a linear regression's NP parameters to one sample at a time.

Header <damp/estimation/rls.hpp>, Category Identification

## Description

The regression is y = φᵀθ. Call `update(φ, y)` once per sample with the regressor φ and the reading y, and read the estimate in `state().theta`. `last_status()` says whether the update was taken.

```cpp
constexpr double kTs = 1e-3;
constexpr auto kRls = design::rls<2>({.memory = 0.5, .p0 = 1e4}, kTs);
static constinit RLS<2, float> rls{kRls};
// each sample: rls.update(ColVec{x1, x2}, y); theta = rls.state().theta;
```

`valid()` only says that the design ran. The estimate is as good as the data: a regressor that does not excite every parameter leaves the covariance `state().covariance` large.

A complex regression, y = φᴴθ, runs on a real design converted: `RLS<NP, damp::complex<float>> rls{res};`, which projects nothing and has no `limits()`.

## Designs

| Design | What it does |
| --- | --- |
| `rls` | Designs a recursive least-squares (RLS) estimator for a linear-in-parameters regression $y = \phi^\top \theta + e$ with `NP` parameters. |

## Construction

- `RLS();`: An estimator with no design to run: not `valid()` until it is assigned one.

```cpp
constexpr RLS();
```

- `RLS(result);`: From a design result in another scalar: converts it with .as<T>() and builds from that.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr RLS(const design::RLSResult<NP, U>& result);
```

- `RLS(design);`: From its design. A failed one does not compile when constant-evaluated, and the error names its status.

```cpp
constexpr RLS(const design::RLSResult<NP, T>& design);
```

## Object functions

| Member | What it is |
| --- | --- |
| `update(φ, y)` | One sample: refused, nothing changed, on a failed design, for a φ or a y that is not finite, or when the covariance is no longer positive. |
| `output(φ)` | The model's output φᵀθ. |
| `state()` | The estimate θ, its covariance P, and the last update's prediction, residual, and gain (`RLSState`). |
| `gains(), set_gains(g), set_gains(res)` | The memory τ and the prior p₀ in force (`design::RLSGains`); change them, or install another design. |
| `limits(), set_limits(lim)` | The box θ is projected into (`design::RLSLimits`), on a real scalar; move it. |
| `forgetting_factor(), sample_time()` | λ, the weight an update gives the past; the design's Ts [s]. |
| `valid(), last_status()` | Whether the design runs; whether the last update was taken or refused. |
| `reset(), reset(θ₀)` | Back to the design's θ₀, or to another, with P = p₀·I. |

### Declarations

- `update(phi, y);`: Updates the estimate with one sample of y = φᵀθ.

```cpp
constexpr void update(const ColVec<NP, T>& phi, T y);
```

Refused (`last_status()`), θ and P unchanged, when the design failed, when the regressor or the reading is not finite, or when λ + φᵀPφ is not positive (P has lost positive semi-definiteness). A regressor of zeros is a valid sample without information: θ stays. An update that is taken does not mean that the data excites every parameter.

| Argument | Meaning |
| --- | --- |
| `phi` | Regressor φ. |
| `y` | Reading. |

- `output(phi);`: Returns the model's output φᵀθ for the regressor `phi`, and changes nothing.

```cpp
constexpr T output(const ColVec<NP, T>& phi) const;
```

- `reset();`: Restarts from the design's θ₀ and the prior covariance p₀·I.

```cpp
constexpr void reset();
```

- `reset(theta0);`: Restarts from `theta0`, projected into the box, and the prior covariance p₀·I.

```cpp
constexpr void reset(const ColVec<NP, T>& theta0);
```

- `gains();`: The memory τ and prior p₀ in force.

```cpp
constexpr design::RLSGains<scalar_type> gains() const;
```

- `set_gains(g);`: Retunes the memory τ and the prior p₀: λ = e^{−Ts/τ} at the design's Ts.

```cpp
constexpr bool set_gains(const design::RLSGains<scalar_type>& g);
```

θ and P are kept; the new p₀ caps tr P from the next update and is the prior of the next reset. Refused (false, nothing changed) on an estimator that is not `valid()` and for a τ or p₀ `design::rls` would refuse.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `set_gains(result);`: Installs another design, in any scalar: the memory τ, the prior p₀, and the θ₀ that `reset()` returns to.

```cpp
template<typename U>
    requires kHeld
constexpr bool set_gains(const design::RLSResult<NP, U>& result);
```

θ, P, and the box stay. It starts a runtime that is not `valid()`, as one built from the design.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

Returns: false, nothing changed, for a failed design, one for another `sample_time()`, or one this scalar cannot hold

- `limits();`: The box θ is projected into.

```cpp
constexpr design::RLSLimits<NP, scalar_type> limits() const;
```

- `set_limits(lim);`: Moves the box θ is projected into, from the next update (θ is not moved now).

```cpp
constexpr bool set_limits(const design::RLSLimits<NP, scalar_type>& lim);
```

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

Returns: false, nothing changed, for a box that is not one (an end NaN or ±Inf, or a lower end above its upper one), or, on a `constexpr` design's ::Tunable whose design has no `ParameterLimits`, for one that bounds anything

- `forgetting_factor();`: λ, the weight each update gives the past (1: never forgets).

```cpp
constexpr scalar_type forgetting_factor() const;
```

- `sample_time();`: [s] The period between updates the design was made for.

```cpp
constexpr scalar_type sample_time() const;
```

- `state();`: θ, P, and the last update's gain and residual.

```cpp
constexpr auto& state() const;
```

- `valid();`: False when it was built from a failed design (or default-constructed).

```cpp
constexpr bool valid() const;
```

- `last_status();`: What the last update did: taken, or refused (θ and P unchanged).

```cpp
constexpr UpdateStatus last_status() const;
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `NP` | Number of parameters. |
| `T` | Scalar type: float, double, or a complex one, which projects nothing. |
| `Gains` | Where the gains live: void, the default, for members, or the constants of a `constexpr` design's Law<kRes, T> (`detail::ConstantGainSet`). |

## References

- "System Identification: Theory for the User" (Ljung, 1999), §11.2
