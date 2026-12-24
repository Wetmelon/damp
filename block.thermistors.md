# Thermistors

Converts the resistance of an NTC thermistor to a temperature, with coefficients fitted from a Beta model or three calibration points.

Header <damp/toolbox/thermistor.hpp>, Category Embedded toolbox

## Overview

The conversion has two parts. A design, at compile time or at start-up, turns the thermistor's data into three Steinhart-Hart coefficients: `design::thermistor_beta` from the R₂₅ and β of a datasheet, adequate over a span of a few tens of kelvin, or `design::steinhart_hart` from three measured points, accurate over a wide span. A `Thermistor` then converts each resistance to a temperature on the tick, in a log and a division.

The resistance comes from a divider: with the thermistor below a fixed resistor $R_f$ on a ratiometric ADC, $R = R_f\,n / (n_{max} - n)$ for a reading of $n$ counts out of $n_{max}$. A resistance that is not finite and positive, a short among them, reads as the hottest temperature, so an over-temperature protection trips. Check the raw reading for a broken wire first, with a `RangeMonitor`.

`Thermistor` is `constexpr` and allocation-free.

## Thermistor

Converts the measured resistance of an NTC thermistor to a temperature.

It uses the Steinhart-Hart relation 1/T = a + b·ln(R) + c·ln(R)³ with a fitted `design::ThermistorResult` (the Beta model is the case c = 0).

Temperatures are in kelvin internally; `celsius` returns degrees Celsius. Give the Steinhart-Hart coefficients directly, or take them from `design::thermistor_beta` (Beta model) or `design::steinhart_hart` (three-point fit).

```cpp
// 10 kΩ NTC, β = 3950, 25 °C reference:
const Thermistor<float> ntc{design::thermistor_beta(10000.0f, 298.15f, 3950.0f)};
const float measured_ohms = 12500.0f; // from the divider, each tick
const float temp_c = ntc.celsius(measured_ohms); // about 20 °C

// Or straight from datasheet Steinhart-Hart coefficients:
const Thermistor<float> ntc2{1.1e-3f, 2.3e-4f, 8.7e-8f};
```

- `Thermistor();`: Constructs a thermistor with all coefficients 0.

```cpp
constexpr Thermistor();
```

- `Thermistor(a, b, c);`: Constructs a thermistor from Steinhart-Hart coefficients (c = 0 for a Beta model).

```cpp
constexpr Thermistor(T a, T b, T c);
```

- `Thermistor(fit);`: Constructs a thermistor from a fit (see `design::thermistor_beta` and `design::steinhart_hart`).

```cpp
constexpr Thermistor(const design::ThermistorResult<T>& fit);
```

A failed fit does not compile when constant-evaluated.

- `kelvin(resistance);`: Returns the temperature in kelvin for a measured resistance [Ω].

```cpp
constexpr T kelvin(T resistance) const;
```

A resistance past the model's hot end (R ≤ 0 or 1/T ≤ 0, for example a shorted sensor), or one that is not finite (a NaN reading, +∞), reads as the largest finite temperature, so over-temperature protection trips instead of seeing ±∞ or NaN.

- `celsius(resistance);`: Returns the temperature in degrees Celsius for a measured resistance [Ω], with the limit cases of `kelvin`.

```cpp
constexpr T celsius(T resistance) const;
```

## See also

- `RangeMonitor`, `Lut1D`
