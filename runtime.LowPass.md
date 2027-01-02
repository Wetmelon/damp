# LowPass

Runs a Butterworth low-pass of order N, as second-order sections in series.

Header <damp/filters/lowpass.hpp>, Category Biquads and cascades

## Description

Call `step(x)` once per sample period. `design::lowpass` designs it, at any order. It runs the sections of a `BiquadCascade`, each a Biquad, with its order in its type: `LowPass<3, float>` is a third-order filter, where the cascade's type counts its two sections. To retune the sections one at a time or run some of them, run the same design on a `BiquadCascade` instead: `BiquadCascade cascade{design::lowpass<3>({.cutoff = fc}, Ts)}`.

```cpp
constexpr double kTs = 1e-3;
constexpr auto   kSmooth = design::lowpass<2>({.cutoff = 10.0}, kTs); // 10 Hz at 1 kHz

static constinit Law<kSmooth, float> lpf; // the coefficients are constants of the type
float smooth = lpf.step(sample);          // once per sample, on each reading

static constinit LowPass<2, float> tunable{kSmooth}; // the coefficients are members, which set_gains changes
```

In float it keeps its gain at DC to a few ulps and its cutoff in place, designed in float or in double, down to about fc·Ts = 5e-5 at low orders, below which the design is refused in float. A higher order refuses sooner: order 8 needs about 8e-5.

`set_gains` needs the coefficients as members: the runtime itself or `Law<kRes, T>::Tunable`. `Law<kRes, T>` holds them as constants of its type and has no `set_gains`.

The delay lines start at 0, so the output rises from 0 to the signal over the first samples. A design that failed does not compile where the filter is constant-evaluated, as above. At run time, and without a design, the filter outputs 0 and `valid()` is false.

Note

The tick does not test its input. A sample that is not finite stays in the delay line, and in every output, until `reset()`. Check the readings before the filter, with `damp::isfinite`.

## Designs

| Design | What it does |
| --- | --- |
| `lowpass` | Designs a Butterworth low-pass, the filter with the flattest passband for its order. |

## Construction

- `LowPass();`: Constructs a filter with no design: it outputs 0 and is not `valid()` until `set_gains` installs one.

```cpp
constexpr LowPass();
```

- `LowPass(result);`: Constructs the filter from its design, in any scalar.

```cpp
template<typename U>
constexpr LowPass(const design::LowPassResult<N, U>& result);
```

A design that `set_gains` would refuse does not compile when constant-evaluated. At run time the filter outputs 0 and is not `valid()`.

## Object functions

- `step(x);`: Filters one sample and returns the output.

```cpp
constexpr T step(T x);
```

- `valid();`: Returns true when the filter runs a design, false when default-constructed or built from a design it refused.

```cpp
constexpr bool valid() const;
```

- `gains();`: Returns the sections in force and their sample time, as `set_gains` takes them.

```cpp
constexpr design::LowPassResult<N, T> gains() const;
```

Its `success` is false while the filter is not `valid()`.

- `sample_time();`: Returns the sample time its design was made for [s].

```cpp
constexpr T sample_time() const;
```

- `set_gains(result);`: Installs the sections of another design of this order, in any scalar, and keeps the delay lines.

```cpp
template<typename U>
constexpr bool set_gains(const design::LowPassResult<N, U>& result);
```

| Argument | Meaning |
| --- | --- |
| `result` | The design to install. |

Returns: True when it is installed. False, with nothing changed, for a failed design, a section whose poles this scalar loses, a coefficient that is not finite, or a Ts that is not finite and positive.

- `reset();`: Clears the delay lines and keeps the coefficients.

```cpp
constexpr void reset();
```

- `reset(x);`: Starts the filter at rest on a constant input `x`: a step(x) returns `x`, with no transient.

```cpp
constexpr bool reset(T x);
```

Use it to start on a sensor's first reading.

Returns: True when it restarted. False, with nothing changed, for a value that is not finite.

- `last_output();`: Returns the last output, what the last step(x) returned.

```cpp
constexpr T last_output() const;
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `N` | Filter order. |
| `T` | Scalar type, float or double. |
| `Gains` | Where the coefficients live. Leave it out for members. `Law<kRes, T>` sets it to the constants of its design. |

## Algorithm

Each section is a Biquad: the direct form written around z = 1, with the rounding of its output fed back, so a float filter far below the sample rate settles within a few ulps of its gain at DC. One difference equation of order N, its denominator multiplied out, would not: the rounding of its coefficients moves the poles next to z = 1 far more than it moves those of a section.

## See also

- `Biquad`, `BiquadCascade`
