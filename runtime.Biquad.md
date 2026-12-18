# Biquad

Runs a second-order IIR section, such as a notch or a band-pass.

Header <damp/filters/biquad.hpp>, Category Filters

## Description

Call `step(x)` once per sample period. Any design that returns a `BiquadResult` runs on it: a notch, a band-pass, an all-pass, a second-order low-pass or high-pass, a peaking section, or a shelf.

```cpp
constexpr double kTs = 1e-3;
constexpr auto   kNotch = design::notch({.center = 50.0, .Q = 5.0}, kTs);

static constinit Law<kNotch, float> notch; // the coefficients are constants of the type
float clean = notch.step(sample);          // once per sample

static constinit Biquad<float> tracking{kNotch}; // the coefficients are members, which set_gains changes
if (!tracking.set_gains(design::notch({.center = f_resonance, .Q = 5.0f}, static_cast<float>(kTs)))) { } // refused: nothing changed
```

The delay line starts at 0, as if the input had been 0 before the first sample. A design that failed does not compile where the filter is constant-evaluated, as above. At run time the filter outputs 0 and `valid()` is false.

On `Law<kRes, T>`, a coefficient of the design that is exactly 0 costs no multiplication.

Note

The tick does not test its input. A sample that is not finite stays in the delay line, and in every output, until `reset()`. Check the readings before the filter, with `damp::isfinite`.

## Designs

| Design | What it does |
| --- | --- |
| `allpass` | Designs a second-order all-pass, which shifts the phase around one frequency and leaves the gain at 1. |
| `bandpass` | Designs a second-order band-pass, which passes a band around one frequency and rejects DC and high frequencies. |
| `highpass_2nd` | Designs a second-order high-pass with a quality factor you set, which removes the DC part and the slow drift of a signal. |
| `highshelf` | Designs a high shelf, which boosts or cuts every frequency above a corner. |
| `lowpass_2nd` | Designs a second-order low-pass with a quality factor you set, which rolls off at 40 dB per decade above its cutoff. |
| `lowshelf` | Designs a low shelf, which boosts or cuts every frequency below a corner. |
| `notch` | Designs a notch, which removes a narrow band around one frequency. |
| `peaking` | Designs a peaking section, which boosts or cuts a band around one frequency. |
| `to_coeffs` | Converts a first-order or second-order model to the coefficients of the section that runs it. |

## Construction

- `Biquad();`: Constructs a filter with no design: it returns its input and is not `valid()` until `set_gains` installs one.

```cpp
constexpr Biquad();
```

- `Biquad(result);`: Constructs the filter from a design in another scalar, converted with `.as<T>()`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr Biquad(const design::BiquadResult<U>& result);
```

- `Biquad(c);`: Constructs the filter from its design.

```cpp
constexpr Biquad(const design::BiquadResult<T>& c);
```

A design that `set_gains` would refuse does not compile when constant-evaluated. At run time the filter outputs 0 and is not `valid()`.

- `Biquad(o);`: Constructs the filter from one in another scalar, its coefficients and its delay line converted.

```cpp
template<typename U, typename G>
    requires kHeld
constexpr Biquad(const Biquad<U, G>& o);
```

## Object functions

- `valid();`: Returns true when the filter runs a design, false when default-constructed or built from a design it refused.

```cpp
constexpr bool valid() const;
```

- `gains();`: Returns the coefficients in force and their sample time, as `set_gains` takes them.

```cpp
constexpr design::BiquadResult<T> gains() const;
```

Its `success` is false while the filter is not `valid()`.

- `sample_time();`: Returns the sample time its design was made for [s].

```cpp
constexpr T sample_time() const;
```

- `step(x);`: Filters one sample and returns the output.

```cpp
constexpr T step(T x);
```

- `reset();`: Clears the delay line and keeps the coefficients.

```cpp
constexpr void reset();
```

- `set_gains(c);`: Installs the coefficients of another design, in any scalar, and keeps the delay line.

```cpp
template<typename U>
    requires kHeld
constexpr bool set_gains(const design::BiquadResult<U>& c);
```

Use it for a notch that follows a resonance.

| Argument | Meaning |
| --- | --- |
| `c` | The design to install. |

Returns: True when it is installed. False, with nothing changed, for a failed design, one whose poles this scalar loses, a coefficient that is not finite, or a Ts that is not finite and positive.

- `last_output();`: Returns the last output, y[n−1] of the delay line.

```cpp
constexpr T last_output() const;
```

- `set_last_output(y1);`: Overwrites the last output, y[n−1] of the delay line, for example to unwind a resonant section against a clamp.

```cpp
constexpr void set_last_output(T y1);
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type, float or double. |
| `Gains` | Where the coefficients live. Leave it out for members. `Law<kRes, T>` sets it to the constants of its design. |

## Algorithm

The section runs in Direct Form I:

$$
y[n] = b_0\,x[n] + b_1\,x[n-1] + b_2\,x[n-2] - a_1\,y[n-1] - a_2\,y[n-2].
$$

## See also

- `BiquadCascade`, `FirstOrderSection`
