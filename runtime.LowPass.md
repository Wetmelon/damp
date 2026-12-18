# LowPass

Runs a low-pass of order N as one difference equation.

Header <damp/filters/lowpass.hpp>, Category Filters

## Description

Call `step(x)` once per sample period. `design::lowpass` designs it, a Butterworth of order 1 to 4. For a higher order, or for order 3 or 4 in float with a cutoff below about a hundredth of the sample rate, use `design::lowpass_sections`, which runs as a `BiquadCascade`.

```cpp
constexpr double kTs = 1e-3;
constexpr auto   kSmooth = design::lowpass<2>({.cutoff = 10.0}, kTs); // 10 Hz at 1 kHz

static constinit Law<kSmooth, float> lpf; // the coefficients are constants of the type
float smooth = lpf.step(sample);          // once per sample

static constinit LowPass<2, float> tunable{kSmooth}; // the coefficients are members, which set_gains changes
```

The delay lines start at 0, so the output rises from 0 to the signal over the first samples. A design that failed does not compile where the filter is constant-evaluated, as above. At run time the filter outputs 0 and `valid()` is false.

Note

The tick does not test its input. A sample that is not finite stays in the delay line, and in every output, until `reset()`. Check the readings before the filter, with `damp::isfinite`.

## Designs

| Design | What it does |
| --- | --- |
| `lowpass` | Designs a Butterworth low-pass of order 1 to 4, the filter with the flattest passband for its order. |

## Construction

- `LowPass(result);`: Constructs the filter from its design, in any scalar.

```cpp
template<typename U>
constexpr LowPass(const design::LowPassResult<N, U>& result);
```

A design that `set_gains` would refuse does not compile when constant-evaluated. At run time the filter outputs 0 and is not `valid()`.

- `LowPass();`: Constructs a filter with no design: it outputs 0 and is not `valid()` until `set_gains` installs one.

```cpp
constexpr LowPass();
```

## Object functions

- `valid();`: Returns true when the filter runs a design, false when default-constructed or built from a design it refused.

```cpp
constexpr bool valid() const;
```

- `gains();`: Returns the coefficients in force and their sample time, as `set_gains` takes them.

```cpp
constexpr design::LowPassResult<N, T> gains() const;
```

Its `success` is false while the filter is not `valid()`.

- `sample_time();`: Returns the sample time its design was made for [s].

```cpp
constexpr T sample_time() const;
```

- `set_gains(result);`: Installs the coefficients of another design of this order, in any scalar, and keeps the delay lines.

```cpp
template<typename U>
    requires kHeld
constexpr bool set_gains(const design::LowPassResult<N, U>& result);
```

| Argument | Meaning |
| --- | --- |
| `result` | The design to install. |

Returns: True when it is installed. False, with nothing changed, for a failed design, one that is not stable in this scalar, a coefficient that is not finite, or a Ts that is not finite and positive.

- `step(x);`: Filters one sample and returns the output.

```cpp
constexpr T step(T x);
```

- `reset();`: Clears the delay lines and keeps the coefficients.

```cpp
constexpr void reset();
```

## Related functions

- `continuous_lpf_exact_step(y, u, omega_c, h);`: Steps a continuous first-order low-pass exactly over a segment with its input held.

```cpp
template<typename T = double>
constexpr T continuous_lpf_exact_step(T y, T u, T omega_c, T h);
```

The filter is ẏ = −ω_c·(y − u), and with u held its solution is

$$
y(h) = u + (y(0) - u)\,e^{-\omega_c h}.
$$

Use it in an event-driven simulation, such as one that steps from one PWM edge to the next, where the sample time varies.

| Argument | Meaning |
| --- | --- |
| `y` | The filter's state at the start of the segment. |
| `u` | The input, held over the segment. |
| `omega_c` | The cutoff [rad/s], 2π·f_c. |
| `h` | The length of the segment [s]. |

Returns: The state at the end of the segment; y itself where h or omega_c is not finite and positive

## Template arguments

| Argument | Meaning |
| --- | --- |
| `N` | Filter order. |
| `T` | Scalar type, float or double. |
| `Gains` | Where the coefficients live. Leave it out for members. `Law<kRes, T>` sets it to the constants of its design. |

## Algorithm

The filter runs in Direct Form I:

$$
y[n] = \sum_{i=0}^{N} b_i\,x[n-i] - \sum_{i=1}^{N} a_i\,y[n-i].
$$
