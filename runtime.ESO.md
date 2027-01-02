# ESO

Runs an extended-state observer, which estimates a plant's output, its derivative and the lumped disturbance on it.

Header <damp/estimation/eso.hpp>, Category Kalman filters and observers

## Description

Call `step(y, u)` once per period, with the reading and the input applied over the period before it:

```cpp
constexpr double kTs = 1e-3;
constexpr auto kRes = design::eso<2>({.bandwidth = 40.0, .b0 = 20.0}, kTs);
static constinit ESO obs{kRes.as<float>()}; // a failed design does not compile

// Each tick, with the reading y and the input u_previous applied over the period before it
float tick(float y, float u_previous) {
    const auto& z = obs.step(y, u_previous); // [ŷ, ẏ, f̂]
    return z[1];                             // ẏ
}
```

The estimate is [ŷ, f̂] on a plant of order 1 and [ŷ, ẏ, f̂] on one of order 2, with the disturbance f in the units of the output's highest derivative, y⁽ⁿ⁾ = f + b₀u. `disturbance_estimate()` gives it in the units of u instead, f̂/b₀, as every estimator's does: `u − obs.disturbance_estimate()` cancels it.

`predict(u)` and `update(y)` are the two halves of a step. For low latency, call `update(y)`, compute, and write the command, then `back_calculate(u_sat)` with the input the plant received, and `predict()`. Through a missed sample, call `predict` alone.

A reading that is not finite, or any reading on an observer that is not `valid()`, is refused: the estimate stays as it was, and `last_status()` says so.

## Designs

| Design | What it does |
| --- | --- |
| `eso` | Designs an extended-state observer (ESO), which estimates a plant's output, its derivatives, and the lumped disturbance on it (model error, load, unknown input). |

## Construction

- `ESO();`: Constructs an observer with no design, which is not `valid()` until it is assigned one; a `Law<kRes, T>` is valid.

```cpp
constexpr ESO();
```

- `ESO(ESOResult<NX, U> result);`: Constructs the observer from a design in another scalar.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr ESO(const design::ESOResult<NX, U>& result);
```

- `ESO(ESOResult<NX, T> result);`: Constructs the observer from its design, at an estimate of 0.

```cpp
constexpr ESO(const design::ESOResult<NX, T>& result);
```

A failed design does not compile when constant-evaluated, and the error names its status. At run time `valid()` is false and the estimate is held.

- `ESO(other);`: Constructs the same observer, with its state, in another scalar, or from a Law<kRes, T> onto members.

```cpp
template<typename U, typename S>
constexpr ESO(const ESO<NX, U, S>& other);
```

## Object functions

- `predict(u);`: Advances the estimate by one period, with the input `u` that the plant receives over it.

```cpp
constexpr void predict(const ColVec<1, T>& u);
```

The input is not tested: one that is not finite makes the estimate not finite, and every reading after it is refused until a `reset()`. Check it first, with `damp::isfinite`, where it can be.

- `predict();`: Advances the estimate by one period, with the last input: that of `back_calculate`, or of the last `predict`.

```cpp
constexpr void predict();
```

- `update(y);`: Corrects the estimate with the reading `y`, without advancing time.

```cpp
constexpr void update(const ColVec<1, T>& y);
```

A reading that is not finite, or any reading on an observer that is not `valid()`, is refused: the estimate stays as it was, and `last_status()` says so.

- `step(y, u);`: Runs one tick, given the reading first and then the last input: predicts with the input, then corrects with the reading.

```cpp
constexpr const ColVec<NX + 1, T>& step(const ColVec<1, T>& y, const ColVec<1, T>& u);
```

With one input and one output, the two swapped compile too, so mind the order.

| Argument | Meaning |
| --- | --- |
| `y` | The reading taken now. |
| `u` | The input applied over the period before it. |

Returns: The estimate, as `state()` gives it.

- `step(y);`: Runs one tick with the last input: that of `back_calculate`, or of the last `step(y, u)`.

```cpp
constexpr const ColVec<NX + 1, T>& step(T y);
```

- `back_calculate(u_sat, u_ff);`: Records the input the plant received, for the next `predict()` or `step(y)`.

```cpp
constexpr void back_calculate(T u_sat, T u_ff = T{0});
```

| Argument | Meaning |
| --- | --- |
| `u_sat` | The input applied, with any feedforward added after the law in it. |
| `u_ff` | Not used: it is here so that the signature is that of the laws. |

- `last_status();`: Returns whether the last update took its reading (`ok`) or refused it (`refused`).

```cpp
constexpr UpdateStatus last_status() const;
```

- `innovation();`: Returns the innovation y − ŷ of the last reading that was taken, 0 before the first.

```cpp
constexpr const ColVec<1, T>& innovation() const;
```

- `valid();`: Returns true when the observer was built from a successful design.

```cpp
constexpr bool valid() const;
```

- `sample_time();`: Returns the sample time its design was made for [s], the period of a `predict`.

```cpp
constexpr T sample_time() const;
```

- `state();`: Returns the estimate, [ŷ, f̂] on a plant of order 1 and [ŷ, ẏ, f̂] on one of order 2.

```cpp
constexpr const ColVec<NX + 1, T>& state() const;
```

- `output();`: Returns the estimate of the output, ŷ.

```cpp
constexpr T output() const;
```

- `disturbance_estimate();`: Returns the estimate of the lumped disturbance in the units of u, f̂/b₀: what adds to u, so that `u − d̂` cancels it.

```cpp
constexpr T disturbance_estimate() const;
```

The last entry of `state()` is f̂ itself, in the units of the output's highest derivative. With b₀ = 0, a plain differentiator, no input cancels it, and this returns 0.

- `last_command();`: Returns the input that the next `predict()` uses: that of `back_calculate`, or of the last tick.

```cpp
constexpr T last_command() const;
```

- `reset();`: Sets the estimate, the innovation, and the last input to 0, and forgets the last status.

```cpp
constexpr void reset();
```

- `reset(z0);`: Restarts the observer from the estimate `z0`, with the innovation and the last input at 0.

```cpp
constexpr bool reset(const ColVec<NX + 1, T>& z0);
```

A start from the first reading, [y₀, 0, 0], avoids the transient of a start from 0.

| Argument | Meaning |
| --- | --- |
| `z0` | The estimate, as `state()` reports it. |

Returns: True when the observer restarted. False, with nothing changed, for an entry that is not finite.

- `set_gains(result);`: Installs another design of the same order, in any scalar, such as one with another bandwidth.

```cpp
template<typename U>
constexpr bool set_gains(const design::ESOResult<NX, U>& result);
```

The estimate and the last input stay. An observer that was not `valid()` starts on the design, as the constructor does. `Law<kRes, T>` has no `set_gains`, since its maps are constants of the type.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `result` | The design, from `design::eso`. |

Returns: True when it is in force. False, with nothing changed, for a failed design, one for another `sample_time()` than a running observer's, an entry that is not finite, and, on a `constexpr` design's `::Tunable`, for a nonzero where its design has an exact 0: a b₀ other than 0 where that design's is 0.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `NX` | Order of the plant, 1 or 2. The observer estimates NX + 1 states. |
| `T` | Scalar type (default: float). |
| `Store` | Where Φ, Γ, and L are stored: members by default. `Law<kRes, T>` names the type that holds them as constants. |

## Algorithm

The observer runs the discrete current estimator that `design::eso` builds:

$$
\bar z_k = \Phi \hat z_{k-1} + \Gamma u_{k-1}, \qquad
   \hat z_k = \bar z_k + L\,(y_k - \bar z_{k,0}) .
$$

## References

- "Discrete implementation and generalization of the extended state observer" (Miklosovic, Radke & Gao, 2006), ACC
