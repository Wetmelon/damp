# ExactDifferentiator

Runs an exact differentiator, which estimates a signal's derivative without differencing its noise.

Header <damp/filters/differentiator.hpp>, Category Kalman filters and observers

## Description

Call `step(f)` once per sample. It returns the derivative estimate, and `value()` gives the signal denoised. A sample that is not finite is refused (`last_status()`), and both estimates hold. Seed the estimates with `reset(value0, derivative0)` when the signal does not start at 0.

```cpp
constexpr double kTs = 1e-4;
// |acceleration| ≤ 3·10⁵ counts/s²
constexpr auto   kRate = design::exact_differentiator({.second_derivative = 3e5}, kTs);
static constinit Law<kRate, float> rate;
// each tick, from the encoder's count, which does not wrap:
// const float counts_per_s = rate.step(static_cast<float>(count));
```

Use it for a speed from an encoder's quantized position, or for the rate in a sliding variable (`STSMCController`); `examples/estimation/encoder_velocity` runs it beside an `EncoderTracker`. Its input must not wrap: a wrapped angle gives a spike at each wrap. Without noise the estimates reach the signal and its derivative in finite time. With noise bounded by ε the derivative's error is of order √(L·ε): it follows the noise's magnitude, not its derivative.

`gains()` and `set_gains(spec)` read and retune it, between ticks, from the context that runs them (Guide: Who owns a law).

## Designs

| Design | What it does |
| --- | --- |
| `exact_differentiator` | Designs Levant's robust exact differentiator, a first-order sliding-mode observer of a signal and its derivative. |

## Construction

- `ExactDifferentiator();`: Constructs a differentiator with no design to run: it is not `valid()` until it is assigned one.

```cpp
constexpr ExactDifferentiator();
```

- `ExactDifferentiator(ExactDifferentiatorResult<U> result);`: Constructs the differentiator from a design in another scalar, converted with `as<T>()`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr ExactDifferentiator(const design::ExactDifferentiatorResult<U>& result);
```

- `ExactDifferentiator(ExactDifferentiatorResult<T> result);`: Constructs the differentiator from its design. A failed one does not compile when constant-evaluated.

```cpp
constexpr ExactDifferentiator(const design::ExactDifferentiatorResult<T>& result);
```

## Object functions

- `step(f);`: Advances the differentiator one sample and returns the derivative estimate.

```cpp
constexpr T step(T f);
```

A sample that is not finite, or any on a differentiator that is not `valid()`, is refused (`last_status()`) and both estimates hold.

| Argument | Meaning |
| --- | --- |
| `f` | Latest measurement of the signal, which must not wrap. |

- `gains();`: Returns L, λ₀, and λ₁ in force.

```cpp
constexpr design::ExactDifferentiatorSpec<T> gains() const;
```

- `sample_time();`: Returns the period the design was made for [s].

```cpp
constexpr T sample_time() const;
```

- `set_gains(spec);`: Retunes the differentiator, both estimates kept.

```cpp
constexpr bool set_gains(const design::ExactDifferentiatorSpec<T>& spec);
```

Returns: True when it is set. False, with nothing changed, on a differentiator that is not `valid()` or for a spec `design::exact_differentiator` would refuse.

- `set_gains(result);`: Installs another design, in any scalar: L, λ₀, and λ₁.

```cpp
template<typename U>
constexpr bool set_gains(const design::ExactDifferentiatorResult<U>& result);
```

Both estimates stay. It starts a runtime that is not `valid()`, as one built from the design.

Returns: True when it is installed. False, with nothing changed, for a failed design, one for another `sample_time()`, or one this scalar cannot hold.

- `value();`: Returns the signal's estimate, denoised.

```cpp
constexpr T value() const;
```

- `derivative();`: Returns the derivative's estimate, as the last `step()` returned it.

```cpp
constexpr T derivative() const;
```

- `valid();`: Returns false when it was built from a failed design, or default-constructed: every sample is then refused.

```cpp
constexpr bool valid() const;
```

- `last_status();`: Returns what the last step did with its sample: taken, or refused and both estimates held.

```cpp
constexpr UpdateStatus last_status() const;
```

- `reset();`: Restarts both estimates from 0, and clears the last status.

```cpp
constexpr void reset();
```

- `reset(value0, derivative0);`: Restarts the estimates from a known value and derivative, and clears the last status.

```cpp
constexpr bool reset(T value0, T derivative0 = T{0});
```

| Argument | Meaning |
| --- | --- |
| `value0` | Estimate of the signal to start from, such as its first measurement. |
| `derivative0` | Estimate of its derivative to start from (default: 0). |

Returns: True when it restarted. False, with nothing changed, for one that is not finite.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type, float or double. |
| `Gains` | Where the gains live: void, the default, for members, or the constants of a `constexpr` design's Law<kRes, T>. |

## References

- "Robust exact differentiation via sliding mode technique" (Levant, 1998), Automatica 34(3), https://doi.org/10.1016/S0005-1098(98)00209-2
