# Scaling

Converts a raw reading to an engineering value with linear interpolation, range rescaling, an affine calibration, and a polynomial evaluation.

Header <damp/toolbox/scaling.hpp>, Category Embedded toolbox

## Overview

These are the first step after an ADC or a counter: a raw number in, a value in units out. Which one for which sensor:

- a sensor that is linear, with a gain and an offset from its datasheet or from two readings at known points: `AffineCal`, built with `two_point_cal`, which also converts back with `invert`;

- a range onto another, as Arduino®'s `map()` does: `rescale`, and `lerp` and `inverse_lerp` for a fraction of a range;

- a curve given as a polynomial, such as a calibration fitted offline: `poly_horner`;

- a curve given as a table of points: `Lut1D` on the Lookup tables page.

#### Example

```cpp
// A 4-20 mA transmitter for 0 to 10 bar, on a 165 Ω shunt into a 12-bit ADC at 3.3 V:
// 4 mA reads 819 counts and 20 mA reads 4095
constexpr auto kBar = two_point_cal(819.0f, 0.0f, 4095.0f, 10.0f); // counts → bar
const float    bar = kBar.apply(static_cast<float>(adc_counts));
const float    volts = rescale(static_cast<float>(adc_counts), 0.0f, 4095.0f, 0.0f, 3.3f);
```

Each is `constexpr`, allocation-free, and keeps no state, so it runs in an interrupt handler and in a `constexpr` table of constants alike.

## AffineCal

Converts a raw reading to an engineering value with `y = gain·x + offset`.

Build one directly, or from two known points with `two_point_cal`.

| Field | Type | Meaning |
| --- | --- | --- |
| `gain` | `T` | Slope applied to the raw value. |
| `offset` | `T` | Constant added after scaling. |

- `apply(x);`: Converts a raw reading to engineering units: `gain·x + offset`.

```cpp
constexpr T apply(T x) const;
```

- `invert(y);`: Converts an engineering value back to a raw reading: `(y − offset) / gain`, or 0 when `gain == 0` (no inverse).

```cpp
constexpr T invert(T y) const;
```

- `as<U>();`: Converts the coefficients to scalar type U.

```cpp
template<typename U>
constexpr AffineCal<U> as() const;
```

## Functions

- `lerp(a, b, t);`: Interpolates linearly between `a` and `b` by the fraction `t`.

```cpp
template<typename T>
    requires damp::is_floating_point_v<T>
constexpr T lerp(T a, T b, T t);
```

Returns `a + (b − a)·t`. `t = 0` gives `a`, `t = 1` gives `b`; values outside [0, 1] extrapolate (use clamp on `t` first if that is unwanted).

- `inverse_lerp(a, b, x);`: Returns the fraction `t` such that `lerp(a, b, t) == x`.

```cpp
template<typename T>
    requires damp::is_floating_point_v<T>
constexpr T inverse_lerp(T a, T b, T x);
```

It returns `(x − a) / (b − a)`. When `a == b` the fraction is undefined, and it returns 0 (the lower endpoint) instead of Inf or NaN.

- `rescale(x, in_lo, in_hi, out_lo, out_hi);`: Maps `x` linearly from the input range onto the output range.

```cpp
template<typename T>
    requires damp::is_floating_point_v<T>
constexpr T rescale(T x, T in_lo, T in_hi, T out_lo, T out_hi);
```

It composes `inverse_lerp` and lerp, mapping `[in_lo, in_hi]` onto `[out_lo, out_hi]`. It does what the Arduino® `map()` idiom does, with the ranges named. The input range must be non-degenerate (`in_lo != in_hi`).

```cpp
float volts = rescale(adc_counts, 0.0f, 4095.0f, 0.0f, 3.3f);
```

- `two_point_cal(raw0, eng0, raw1, eng1);`: Builds the `AffineCal` that passes through two `(raw, engineering)` points.

```cpp
template<typename T>
    requires damp::is_floating_point_v<T>
constexpr AffineCal<T> two_point_cal(T raw0, T eng0, T raw1, T eng1);
```

| Argument | Meaning |
| --- | --- |
| `raw0` | Raw reading at the first point. |
| `eng0` | Engineering value at the first point. |
| `raw1` | Raw reading at the second point. |
| `eng1` | Engineering value at the second point. |

Returns: The `AffineCal` that reproduces both points; with `raw0 == raw1` there is no slope to fit, and it is the constant `eng0` (gain 0).

- `poly_horner(coeffs, x);`: Evaluates a polynomial at `x` by Horner's method.

```cpp
template<size_t N, typename T>
    requires damp::is_floating_point_v<T>
constexpr T poly_horner(const RowVec<N, T>& coeffs, T x);
```

Coefficients are in ascending power order: `coeffs[0]` is the constant term, so the result is `coeffs[0] + coeffs[1]·x + coeffs[2]·x² + …`.

```cpp
// Calibration curve c0 + c1·r + c2·r²:
constexpr RowVec c{0.1f, 2.0e-3f, -5.0e-7f};
float eng = poly_horner(c, raw);
```

## See also

- `Lut1D`, `io::AnalogInput`
