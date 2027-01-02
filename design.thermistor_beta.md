# design::thermistor_beta

Designs the Steinhart-Hart coefficients of an NTC thermistor from its Beta model, which takes one calibration point and the material constant β.

Header <damp/toolbox/thermistor.hpp>, Category Embedded toolbox

## Overview

Construct a `Thermistor` from the result to convert resistances to temperatures.

## Description

- `design::thermistor_beta(r0, t0_K, beta);`: Fits the Beta model of an NTC thermistor from one calibration point and the material constant β.

```cpp
template<typename T = float>
constexpr ThermistorResult<T> design::thermistor_beta(T r0, T t0_K, T beta);
```

The Beta model is

$$
\frac{1}{T} = \frac{1}{T_0} + \frac{1}{\beta}\,\ln\frac{R}{R_0}
$$

where $T_0$ is a reference temperature [K] at which the thermistor reads $R_0$: 298.15 K and R₂₅ on most datasheets. It is adequate over a span of a few tens of kelvin around $T_0$; past that, fit three points with `design::steinhart_hart`. In Steinhart-Hart form it has $c = 0$, $a = 1/T_0 - \ln(R_0)/\beta$, and $b = 1/\beta$.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `r0` | `T` | Reference resistance [Ω] at temperature t0. |
| `t0_K` | `T` | Reference temperature [K] (e.g. 298.15 for 25 °C). |
| `beta` | `T` | Material constant β [K]. |

## Output arguments

The coefficients as a `design::ThermistorResult` in Steinhart-Hart form.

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

- "Thermistors in Single Supply Temperature Sensing Circuits" (Baker, 1999), Microchip AN685
