# CutoffSpec

Sets the cutoff of a first-order filter or a Butterworth filter.

Header <damp/filters/iir_design.hpp>, Category Filters

## Description

There is no Q to set. A first-order filter has none, and the Qs of a Butterworth filter follow from its order. `SecondOrderSpec` sets one.

## Fields

```cpp
design::CutoffSpec{.cutoff = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.cutoff` | `T` | [Hz] The −3 dB frequency, > 0 and below Nyquist where the design is sampled. |

## Example call

```cpp
constexpr auto kRes = design::lowpass_1st(design::CutoffSpec{.cutoff = …}, kTs);
```

## Designs

- `design::highpass` its `spec` argument

- `design::highpass_1st` its `spec` argument

- `design::lowpass` its `spec` argument

- `design::lowpass_1st` its `spec` argument
