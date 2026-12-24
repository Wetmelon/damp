# design::steinhart_hart

Designs the Steinhart-Hart coefficients of an NTC thermistor from three (resistance, temperature) measurements, an accurate fit across a wide range. Construct a `Thermistor` from the result to convert resistances to temperatures.

Header <damp/toolbox/thermistor.hpp>, Category Embedded toolbox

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

$$
\frac{1}{T} = a + b\,\ln R + c\,(\ln R)^3
$$

Given three (resistance, temperature) measurements, the three coefficients are the unique solution of the linear system

$$
\begin{bmatrix} 1 & \ln R_1 & (\ln R_1)^3 \\ 1 & \ln R_2 & (\ln R_2)^3 \\ 1 & \ln R_3 & (\ln R_3)^3 \end{bmatrix}
   \begin{bmatrix} a \\ b \\ c \end{bmatrix} =
   \begin{bmatrix} 1/T_1 \\ 1/T_2 \\ 1/T_3 \end{bmatrix}
$$

which is solved with `mat::solve`. Spread the calibration points across the operating range (low, middle, high) for the best accuracy over it.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `p1` | `damp::pair<T, T>` | Calibration point {resistance [Ω], temperature [K]}. |
| `p2` | `damp::pair<T, T>` | Calibration point {resistance [Ω], temperature [K]}. |
| `p3` | `damp::pair<T, T>` | Calibration point {resistance [Ω], temperature [K]}. |

## Output arguments

The coefficients as a `design::ThermistorResult` (check `success`).

- `ThermistorResult`: Holds the Steinhart-Hart coefficients of an NTC thermistor and whether the fit succeeded.

Both the Beta model and a full Steinhart-Hart fit evaluate as 1/T = a + b·ln(R) + c·ln(R)³, so one coefficient triple (a, b, c) describes either. The Beta model has c = 0.

| Member | Meaning |
| --- | --- |
| `a` | Steinhart-Hart a. |
| `b` | Steinhart-Hart b. |
| `c` | Steinhart-Hart c (0 for a Beta-model fit). |
| `success` | True if the inputs were finite and physical and the fit was not singular. |

#### Functions

- `as<U>();`: Converts the coefficients to scalar type U.

```cpp
template<typename U>
constexpr ThermistorResult<U> as() const;
```

## References

- "Calibration curves for thermistors" (Steinhart & Hart, 1968), Deep-Sea Research 15(4)
