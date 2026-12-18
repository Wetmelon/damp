# design::steinhart_hart

Designs the Steinhart-Hart coefficients of an NTC thermistor from three (resistance, temperature) measurements, an accurate fit across a wide range. Construct a `Thermistor` from the result to convert resistances to temperatures.

Header <damp/toolbox/thermistor.hpp>, Category Toolbox

## Description

- `design::steinhart_hart(p1, p2, p3);`: Fits the Steinhart-Hart equation of an NTC thermistor to three calibration points.

```cpp
template<typename T = float>
constexpr ThermistorResult<T> design::steinhart_hart(
    damp::pair<T, T> p1,
    damp::pair<T, T> p2,
    damp::pair<T, T> p3);
```

The equation is

1/T = a + b·ln(R) + c·ln(R)³

Given three (resistance, temperature) measurements the three coefficients are the unique solution of the linear system

⎡1 ln(R₁) ln(R₁)³⎤ ⎡a⎤ ⎡1/T₁⎤ ⎢1 ln(R₂) ln(R₂)³⎥ ⎢b⎥ = ⎢1/T₂⎥ ⎣1 ln(R₃) ln(R₃)³⎦ ⎣c⎦ ⎣1/T₃⎦

which is solved with `mat::solve`. Spread the calibration points across the operating range (low, middle, high) for the best accuracy over it.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `p1` | `damp::pair<T, T>` | Calibration point {resistance [Ω], temperature [K]}. |
| `p2` | `damp::pair<T, T>` | Calibration point {resistance [Ω], temperature [K]}. |
| `p3` | `damp::pair<T, T>` | Calibration point {resistance [Ω], temperature [K]}. |

## Output arguments

The coefficients as a `design::ThermistorResult` (check `success`).

| Member | Meaning |
| --- | --- |
| `a` | Steinhart-Hart a. |
| `b` | Steinhart-Hart b. |
| `c` | Steinhart-Hart c (0 for a Beta-model fit). |
| `success` | True if the inputs were finite and physical and the fit was not singular. |

## References

- "Calibration curves for thermistors" (Steinhart & Hart, 1968), Deep-Sea Research 15(4)
