# BiquadCascade

Runs an IIR filter of any order as second-order sections in series.

Header <damp/filters/biquad.hpp>, Category Filters

## Description

Call `step(x)` once per sample period: each section filters the output of the one before it. A cascade is more accurate than one difference equation for a filter above second order, because the rounding of its coefficients moves the poles less. Design it with `design::lowpass_sections` or `design::highpass_sections` (a Butterworth of any order), or with `design::second_order_sections` (any transfer function in z).

```cpp
constexpr double kTs = 1e-3;
constexpr auto   kSmooth = design::lowpass_sections<4>({.cutoff = 100.0}, kTs); // 2 sections

static constinit Law<kSmooth, float> lpf; // the coefficients are constants of the type
float smooth = lpf.step(sample);          // once per sample

static constinit BiquadCascade<2, float> tunable{kSmooth}; // the coefficients are members, which set_gains changes
```

The delay lines start at 0, as if the input had been 0 before the first sample. A design that failed does not compile where the filter is constant-evaluated, as above. At run time the filter outputs 0 and `valid()` is false.

`set_gains`, `set_section`, `section(i)`, and `step(x, n_active)` need the coefficients as members, so `Law<kRes, T>` does not have them.

Note

The tick does not test its input. A sample that is not finite stays in the delay line, and in every output, until `reset()`. Check the readings before the filter, with `damp::isfinite`.

## Designs

| Design | What it does |
| --- | --- |
| `allpass` | Designs a second-order all-pass, which shifts the phase around one frequency and leaves the gain at 1. |
| `bandpass` | Designs a second-order band-pass, which passes a band around one frequency and rejects DC and high frequencies. |
| `highpass_2nd` | Designs a second-order high-pass with a quality factor you set, which removes the DC part and the slow drift of a signal. |
| `highpass_sections` | Designs a Butterworth high-pass of any order as a cascade of second-order sections. |
| `highshelf` | Designs a high shelf, which boosts or cuts every frequency above a corner. |
| `lowpass_2nd` | Designs a second-order low-pass with a quality factor you set, which rolls off at 40 dB per decade above its cutoff. |
| `lowpass_sections` | Designs a Butterworth low-pass of any order as a cascade of second-order sections. |
| `lowshelf` | Designs a low shelf, which boosts or cuts every frequency below a corner. |
| `notch` | Designs a notch, which removes a narrow band around one frequency. |
| `peaking` | Designs a peaking section, which boosts or cuts a band around one frequency. |
| `second_order_sections` | Factors a discrete filter of any order into a cascade of second-order sections. |
| `to_coeffs` | Converts a first-order or second-order model to the coefficients of the section that runs it. |

## Construction

- `BiquadCascade();`: Constructs a cascade with no design: it returns its input and is not `valid()` until every section has a design.

```cpp
constexpr BiquadCascade();
```

- `BiquadCascade(result);`: Constructs the cascade from a design in another scalar, converted with `.as<T>()`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr BiquadCascade(const design::SecondOrderSectionsResult<NSections, U>& result);
```

- `BiquadCascade(result);`: Constructs the cascade from its design.

```cpp
constexpr BiquadCascade(const design::SecondOrderSectionsResult<NSections, T>& result);
```

A design that `set_gains` would refuse does not compile when constant-evaluated. At run time the cascade outputs 0 and is not `valid()`.

- `BiquadCascade(sections);`: Constructs the cascade from sections of your own, in cascade order, all designed at the same sample time.

```cpp
constexpr BiquadCascade(const damp::array<design::BiquadResult<T>, NSections>& sections);
```

## Object functions

- `valid();`: Returns true when every section runs a design, false when default-constructed or built from a design it refused.

```cpp
constexpr bool valid() const;
```

- `gains();`: Returns the sections in force and their sample time, as `set_gains` takes them.

```cpp
constexpr design::SecondOrderSectionsResult<NSections, T> gains() const;
```

Its `success` is false while the cascade is not `valid()`.

- `sample_time();`: Returns the sample time its design was made for [s].

```cpp
constexpr T sample_time() const;
```

- `step(x);`: Filters one sample through every section and returns the output.

```cpp
constexpr T step(T x);
```

- `step(x, n_active);`: Filters one sample through the first `n_active` sections only, and returns the output.

```cpp
constexpr T step(T x, size_t n_active);
```

The sections it skips keep their delay lines. An `n_active` past the last section runs them all.

- `set_gains(result);`: Installs the sections of another design with as many sections, in any scalar, and keeps each delay line.

```cpp
template<typename U>
    requires kHeld
constexpr bool set_gains(const design::SecondOrderSectionsResult<NSections, U>& result);
```

| Argument | Meaning |
| --- | --- |
| `result` | The design to install. |

Returns: True when it is installed. False, with nothing changed, for a failed design, a section whose poles this scalar loses, a coefficient that is not finite, or sections that are not all at the design's Ts.

- `set_section(i, c);`: Installs the coefficients of one section and keeps its delay line.

```cpp
constexpr bool set_section(size_t i, const design::BiquadResult<T>& c);
```

| Argument | Meaning |
| --- | --- |
| `i` | The section, from 0. |
| `c` | The design to install. |

Returns: True when it is installed. False, with nothing changed, for an i past the last section, a Ts other than that of the other sections, or a design that `Biquad::set_gains` refuses.

- `section(i);`: Returns section i, to reset it alone, for example.

```cpp
constexpr Biquad<T>& section(size_t i);
```

i must be below NSections: it is not checked.

- `section(i);`: Returns section i, to read its coefficients.

```cpp
constexpr const Biquad<T>& section(size_t i) const;
```

i must be below NSections: it is not checked.

- `reset();`: Clears every section's delay line and keeps the coefficients.

```cpp
constexpr void reset();
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `NSections` | Number of sections. |
| `T` | Scalar type, float or double. |
| `Gains` | Where the coefficients live. Leave it out for members. `Law<kRes, T>` sets it to the constants of its design. |

## See also

- `Biquad`, `LowPass`
