# ThermistorPoint

Holds a measured point of a thermistor: its resistance at a temperature.

Header <damp/toolbox/thermistor.hpp>, Category Embedded toolbox

## Fields

```cpp
design::ThermistorPoint{.resistance = …, .temperature = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.resistance` | `T` | Resistance [Ω], > 0. |
| `.temperature` | `T` | Temperature [K], > 0. |

## Example call

```cpp
constexpr auto kRes = design::steinhart_hart(design::ThermistorPoint{.resistance = …, .temperature = …}, design::ThermistorPoint{.resistance = …, .temperature = …}, design::ThermistorPoint{.resistance = …, .temperature = …});
```

## Designs

- `design::steinhart_hart` its `p1` argument
