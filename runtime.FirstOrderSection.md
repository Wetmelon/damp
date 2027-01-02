# FirstOrderSection

Runs a first-order IIR section, such as a high-pass (washout) or a low-pass.

Header <damp/filters/first_order_section.hpp>, Category First order

## Description

Call `step(x)` once per sample period. The design sets the shape: `design::lowpass_1st` smooths a signal, as an RC filter or an exponential moving average does; `design::highpass_1st` removes its DC part and its slow drift, as a DC blocker or a washout does; and `design::to_coeffs` converts a first-order model of your own, such as a lead or a lag. Use a high-pass to remove the drift of an integrating sensor, to AC-couple a signal, or to take a perturbation from its operating point.

```cpp
constexpr double kTs = 1e-3;
constexpr auto   kWashout = design::highpass_1st({.cutoff = 2.0}, kTs); // 2 Hz at 1 kHz

static constinit Law<kWashout, float> washout; // the coefficients are constants of the type
float ac = washout.step(sample);               // once per sample, on each reading

static constinit FirstOrderSection<float> tunable{kWashout}; // the coefficients are members, which set_gains changes
```

In float the section keeps its gain at DC to a few ulps, designed in float or in double, down to a cutoff of about fs/10⁷.

`set_gains` needs the coefficients as members: the runtime itself or `Law<kRes, T>::Tunable`. `Law<kRes, T>` holds them as constants of its type and has no `set_gains`.

The delay line starts at 0, as if the input had been 0 before the first sample. A design that failed does not compile where the filter is constant-evaluated, as above. At run time, and without a design, the filter outputs 0 and `valid()` is false.

Note

The tick does not test its input. A sample that is not finite stays in the delay line, and in every output, until `reset()`. Check the readings before the filter, with `damp::isfinite`.

## Designs

| Design | What it does |
| --- | --- |
| `highpass_1st` | Designs a first-order high-pass (a washout), which removes the DC part and the slow drift of a signal and passes its fast changes. |
| `lowpass_1st` | Designs a first-order low-pass, which smooths a signal and rolls off at 20 dB per decade above its cutoff. |
| `to_coeffs` | Converts a first-order or second-order model to the coefficients of the section that runs it. |

## Construction

- `FirstOrderSection();`: Constructs a filter with no design: it outputs 0 and is not `valid()` until `set_gains` installs one.

```cpp
constexpr FirstOrderSection();
```

- `FirstOrderSection(FirstOrderSectionResult<T> result);`: Constructs the filter from its design.

```cpp
constexpr FirstOrderSection(const design::FirstOrderSectionResult<T>& result);
```

A design that `set_gains` would refuse does not compile when constant-evaluated. At run time the filter outputs 0 and is not `valid()`.

- `FirstOrderSection(FirstOrderSectionResult<U> result);`: Constructs the filter from a design in another scalar, converted with `.as<T>()`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr FirstOrderSection(const design::FirstOrderSectionResult<U>& result);
```

## Object functions

- `step(x);`: Filters one sample and returns the output.

```cpp
constexpr T step(T x);
```

- `reset();`: Clears the delay line and keeps the coefficients.

```cpp
constexpr void reset();
```

- `reset(x);`: Starts the filter at rest on a constant input `x`: a step(x) gives `x` times the gain at DC, with no transient.

```cpp
constexpr bool reset(T x);
```

Use it to start a sensor's filter on its first reading. A filter with a pole at z = 1 has no such rest, and starts from an output of 0.

Returns: True when it restarted. False, with nothing changed, for a value that is not finite.

- `last_output();`: Returns the last output, y[n−1] of the delay line.

```cpp
constexpr T last_output() const;
```

- `valid();`: Returns true when the filter runs a design, false when default-constructed or built from a design it refused.

```cpp
constexpr bool valid() const;
```

- `gains();`: Returns the coefficients in force and their sample time, as `set_gains` takes them.

```cpp
constexpr design::FirstOrderSectionResult<T> gains() const;
```

Its `success` is false while the filter is not `valid()`.

- `sample_time();`: Returns the sample time its design was made for [s].

```cpp
constexpr T sample_time() const;
```

- `set_gains(result);`: Installs the coefficients of another design, in any scalar, and keeps the delay line.

```cpp
template<typename U>
constexpr bool set_gains(const design::FirstOrderSectionResult<U>& result);
```

| Argument | Meaning |
| --- | --- |
| `result` | The design to install. |

Returns: True when it is installed. False, with nothing changed, for a failed design, one whose pole this scalar loses, a coefficient that is not finite, or a Ts that is not finite and positive.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type, float or double. |
| `Gains` | Where the coefficients live. Leave it out for members. `Law<kRes, T>` sets it to the constants of its design. |

## Algorithm

The section is the direct form written around z = 1, as Biquad's, with the numerator and the denominator at z = 1, $\beta = b_0 + b_1$ and $\kappa = 1 + a_1$, and the rounding of the output fed back:

$$
d[n] = \beta\,x[n-1] + b_0\,\Delta x[n] - \kappa\,y[n-1] + e[n-1],\qquad
   y[n] = y[n-1] + d[n],\qquad e[n] = d[n] - (y[n] - y[n-1]),
$$

with $\Delta x[n] = x[n] - x[n-1]$. Without e it is Direct Form I term for term, $y[n] = b_0\,x[n] + b_1\,x[n-1] - a_1\,y[n-1]$. e is what the rounded sum y lost of d, exactly (Fast2Sum, where |d| ≤ |y[n−1]|), and goes into the next increment: y and e hold the output to about ε², and the rounding of y moves it by an ulp at most.

What it guards against. Far below the sample rate the pole sits next to z = 1, and each sample adds κ·(x − y) to the output, which is lost to rounding once it is under half an ulp of y: without e, a float section would stall about ε/κ off its gain at DC. Carried in e, the increments add up: it settles within a few ulps of its gain at DC, from the rounding of βx and κy, down to fc = fs/10⁷. It costs four additions and one word of state more than Direct Form I.

## References

- "The implementation of recursive digital filters for high-fidelity audio" (Dattorro, 1988), J. Audio Eng. Soc. 36(11): error feedback, the rounding of the accumulator fed into the next sample
- "A floating-point technique for extending the available precision" (Dekker, 1971), Numerische Mathematik 18(3): Fast2Sum, the rounding error of a sum, exact

## See also

- `design::highpass_1st`, `design::lowpass_1st`, `Biquad`
