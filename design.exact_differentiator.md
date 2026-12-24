# design::exact_differentiator

Designs Levant's robust exact differentiator, a first-order sliding-mode observer of a signal and its derivative. You give it an upper bound `L` on the signal's second derivative. If `L` is too small, the estimate lags a fast signal. If it is too large, the estimate rings at the sample rate. Deploy the result as `Law<kRes, T>` or `ExactDifferentiator diff{res.as<float>()}`.

Header <damp/filters/differentiator.hpp>, Category Kalman filters and observers

## Example

```cpp
constexpr double kTs = 1e-4;
constexpr auto   kRate = design::exact_differentiator({.second_derivative = 500.0}, kTs); // |acceleration| ≤ 500 rad/s²
static constinit Law<kRate, float> rate;
// each tick, the shaft's unwrapped angle [rad]: const float omega = rate.step(angle);
```

## Description

- `design::exact_differentiator(spec, Ts, opts...);`: Designs an exact differentiator, which estimates a signal's derivative without differencing its noise.

```cpp
template<typename T, typename... Opts>
    requires damp::floating_point<T>
constexpr ExactDifferentiatorResult<T> design::exact_differentiator(
    const ExactDifferentiatorSpec<T>& spec,
    T Ts,
    const Opts&... opts);
```

Its input must be continuous: an angle that wraps, as a PLL's or a single-turn encoder's does, gives a spike in the derivative at each wrap. Give it an unwrapped position, such as an encoder's count or its turns from an anchor.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `ExactDifferentiatorSpec<T>` | Bound L on the second derivative, and the gains λ₀ and λ₁. |
| `Ts` | `T` | Sample period [s], finite and positive. |
| `opts` | `Opts...` | None: passing any option fails to compile. |

## Output arguments

Design result (`ExactDifferentiatorResult`) holding the spec, Ts, and status.

| Member | Meaning |
| --- | --- |
| `gains` | Second-derivative bound L and gains λ₀, λ₁. |
| `Ts` | Sample period [s]. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

#### Functions

- `as<U>();`: The same design in another scalar.

```cpp
template<typename U>
constexpr ExactDifferentiatorResult<U> as() const;
```

The result runs as `ExactDifferentiator`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | `second_derivative`, `lambda0`, or `lambda1` is not finite and positive, or a per-tick gain, λ₀·√L·Ts or λ₁·L·Ts, underflows to 0 or overflows in `T`. |

## Algorithm

The tick is Levant's first-order differentiator, stepped by explicit Euler at `Ts`:

$$
\dot z_0 = -\lambda_0 L^{1/2} |z_0 - f|^{1/2} \operatorname{sign}(z_0 - f) + z_1,\qquad
   \dot z_1 = -\lambda_1 L \operatorname{sign}(z_0 - f).
$$

## References

- "Robust exact differentiation via sliding mode technique" (Levant, 1998), Automatica 34(3), https://doi.org/10.1016/S0005-1098(98)00209-2
