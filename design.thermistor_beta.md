# design::thermistor_beta

Designs the Steinhart-Hart coefficients of an NTC thermistor from its Beta model, which takes one calibration point and the material constant β. Construct a `Thermistor` from the result to convert resistances to temperatures.

Header <damp/toolbox/thermistor.hpp>, Category Toolbox

## Description

- `design::thermistor_beta(r0, t0_K, beta);`: Fits the Beta model of an NTC thermistor from one calibration point and the material constant β.

```cpp
template<typename T = float>
constexpr ThermistorResult<T> design::thermistor_beta(T r0, T t0_K, T beta);
```

The Beta model is

1/T = 1/T₀ + (1/β)·ln(R/R₀)

where T₀ is a reference temperature [K] at which the thermistor reads R₀. It is adequate over a moderate span. In Steinhart-Hart form it has c = 0, a = 1/T₀ − (1/β)·ln(R₀) and b = 1/β.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `r0` | `T` | Reference resistance [Ω] at temperature t0. |
| `t0_K` | `T` | Reference temperature [K] (e.g. 298.15 for 25 °C). |
| `beta` | `T` | Material constant β [K]. |

## Output arguments

The coefficients as a `design::ThermistorResult` in Steinhart-Hart form.

| Member | Meaning |
| --- | --- |
| `a` | Steinhart-Hart a. |
| `b` | Steinhart-Hart b. |
| `c` | Steinhart-Hart c (0 for a Beta-model fit). |
| `success` | True if the inputs were finite and physical and the fit was not singular. |
