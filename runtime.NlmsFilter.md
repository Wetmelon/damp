# NlmsFilter

Runs a FIR filter that learns its weights from a desired signal (normalized LMS).

Header <damp/filters/fir.hpp>, Category FIR and averages

## Description

Call `step(x, d)` once per sample period with the input x and the desired output d. The filter adapts its weights so that its output follows d. Use it to identify the impulse response of a system (x is its input, d its output), or to cancel interference (x is a reference for the interference, d the signal that contains it, and `last_error()` the signal without it).

There is no design. The filter starts with MaxTaps weights, all 0, and a step size of 0.5, which `set_gains` changes. A larger step size adapts faster and follows more noise. Keep it below 2 for stability, which `set_gains` does not check. `coefficients(Ts)` returns the weights as a design, which a `FirFilter` runs without adapting.

```cpp
NlmsFilter<32> canceller;
if (!canceller.set_gains({.taps = 16, .step_size = 0.1f, .regularization = 1e-6f})) { } // refused: nothing changed

static_cast<void>(canceller.step(reference, measured)); // once per sample
float clean = canceller.last_error();
```

`set_gains` takes a `design::NlmsSpec`: `.taps`, the number of weights; `.step_size`, μ; and `.regularization`, ε, in the input's units squared, which limits the step while the input is small. With the default ε of 0 the adaptation does not depend on the scale of the input. A tick whose last samples are all 0 leaves the weights as they are.

Note

The tick does not test its inputs. An x or a d that is not finite can make every weight NaN, until `reset()`. Check the readings before the filter, with `damp::isfinite`.

## Construction

- `NlmsFilter();`: Constructs a filter with MaxTaps weights, all 0, and a step size of 0.5.

```cpp
constexpr NlmsFilter();
```

## Object functions

- `step(x, d);`: Filters one sample, then adapts the weights toward the desired output.

```cpp
constexpr T step(T x, T d);
```

| Argument | Meaning |
| --- | --- |
| `x` | The input sample. |
| `d` | The desired output for this sample. |

Returns: The output, from the weights before they adapt.

- `gains();`: Returns the length, the step size, and the regularization in force.

```cpp
constexpr design::NlmsSpec<T> gains() const;
```

- `set_gains(spec);`: Sets the length, the step size, and the regularization.

```cpp
constexpr bool set_gains(const design::NlmsSpec<T>& spec);
```

The same length keeps the weights and the delay line. Another length clears them.

| Argument | Meaning |
| --- | --- |
| `spec` | The settings (`design::NlmsSpec`). |

Returns: True when they are set. False, with nothing changed, for a length that is not 1 to MaxTaps, or a step size or a regularization that is negative or not finite.

- `reset();`: Clears the weights, the delay line, and the last error, and keeps the settings.

```cpp
constexpr void reset();
```

- `n_taps();`: Returns the number of weights in force.

```cpp
constexpr size_t n_taps() const;
```

- `last_error();`: Returns the error of the last tick, the desired output less the output.

```cpp
constexpr T last_error() const;
```

- `coefficient(k);`: Returns the weight of the sample k ticks ago, or 0 for a k past the last one.

```cpp
constexpr T coefficient(size_t k) const;
```

- `coefficients(Ts);`: Returns the weights as a design that a `FirFilter` runs.

```cpp
constexpr design::FirResult<MaxTaps, T> coefficients(T Ts) const;
```

| Argument | Meaning |
| --- | --- |
| `Ts` | The sample time of the design [s], which the adaptation does not need. |

Returns: The weights as they are now (`design::FirResult`).

## Returned types

### `NlmsSpec`

Sets the length and the adaptation rate of an `NlmsFilter`.

A larger step size μ adapts faster and follows more noise, and 0 holds the weights.

| Field | Type | Meaning |
| --- | --- | --- |
| `taps` | `size_t` | The number of weights, 1 to MaxTaps. |
| `step_size` | `T` | The step size μ, ≥ 0 and below 2 for stability, which `set_gains` does not check; left out, 0.5. |
| `regularization` | `T` | ε, ≥ 0, in the input's units squared. It limits the step on a small input; left out, 0. |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `MaxTaps` | The most weights it can have. |
| `T` | Scalar type, float or double. |

## Algorithm

Each tick computes the output and its error, then moves the weights along the input:

$$
y[n] = \mathbf{b}^\top \mathbf{x},\qquad e[n] = d[n] - y[n],\qquad
   \mathbf{b} \leftarrow \mathbf{b} + \frac{\mu\,e[n]}{\varepsilon + \|\mathbf{x}\|^2}\,\mathbf{x},
$$

where $\mathbf{x}$ holds the last samples of the input, the newest first.

## References

- "Adaptive Filter Theory" (Haykin), NLMS algorithm
