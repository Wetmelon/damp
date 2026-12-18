# FirstOrderSection

Runs a first-order IIR section, such as a high-pass (washout) or a low-pass.

Header <damp/filters/first_order_section.hpp>, Category Filters

## Description

Call `step(x)` once per sample period. The design sets the shape: `design::highpass_1st` removes the DC part and the slow drift of a signal, `design::lowpass_1st` smooths it, and `design::to_coeffs` converts a first-order model of your own. Use a high-pass to remove the drift of an integrating sensor, to AC-couple a signal, or to take a perturbation from its operating point.

```cpp
constexpr double kTs = 1e-3;
constexpr auto   kWashout = design::highpass_1st({.cutoff = 2.0}, kTs); // 2 Hz at 1 kHz

static constinit Law<kWashout, float> washout; // the coefficients are constants of the type
float ac = washout.step(sample);               // once per sample

static constinit FirstOrderSection<float> tunable{kWashout}; // the coefficients are members, which set_gains changes
```

The delay line starts at 0, as if the input had been 0 before the first sample. A design that failed does not compile where the filter is constant-evaluated, as above. At run time the filter outputs 0 and `valid()` is false.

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

- `FirstOrderSection(result);`: Constructs the filter from a design in another scalar, converted with `.as<T>()`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr FirstOrderSection(const design::FirstOrderSectionResult<U>& result);
```

- `FirstOrderSection(c);`: Constructs the filter from its design.

```cpp
constexpr FirstOrderSection(const design::FirstOrderSectionResult<T>& c);
```

A design that `set_gains` would refuse does not compile when constant-evaluated. At run time the filter outputs 0 and is not `valid()`.

## Object functions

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

- `set_gains(c);`: Installs the coefficients of another design, in any scalar, and keeps the delay line.

```cpp
template<typename U>
    requires kHeld
constexpr bool set_gains(const design::FirstOrderSectionResult<U>& c);
```

| Argument | Meaning |
| --- | --- |
| `c` | The design to install. |

Returns: True when it is installed. False, with nothing changed, for a failed design, one whose pole this scalar loses, a coefficient that is not finite, or a Ts that is not finite and positive.

- `step(x);`: Filters one sample and returns the output.

```cpp
constexpr T step(T x);
```

- `reset();`: Clears the delay line and keeps the coefficients.

```cpp
constexpr void reset();
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type, float or double. |
| `Gains` | Where the coefficients live. Leave it out for members. `Law<kRes, T>` sets it to the constants of its design. |

## Algorithm

The section runs in Direct Form I:

$$
y[n] = b_0\,x[n] + b_1\,x[n-1] - a_1\,y[n-1].
$$

## See also

- `design::highpass_1st`, `design::lowpass_1st`, `Biquad`
