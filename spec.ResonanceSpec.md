# ResonanceSpec

Sets the center and the quality factor of a notch, a band-pass, or an all-pass.

Header <damp/filters/iir_design.hpp>, Category Filters

## Description

The −3 dB bandwidth of a notch or a band-pass is center/Q, sampled or not. A sampled one needs it below Nyquist, as it needs the center. On an all-pass, Q sets how steeply the phase falls through the center. Q is required: braces that leave it out do not compile.

## Fields

```cpp
design::ResonanceSpec{.center = …, .Q = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.center` | `T` | [Hz] The center frequency, > 0 and below Nyquist where the design is sampled. |
| `.Q` | `T` | The quality factor, > 0: higher is narrower (required). |

## Example call

```cpp
constexpr auto kRes = design::notch(design::ResonanceSpec{.center = …, .Q = …}, kTs);
```

## Designs

- `design::allpass` its `spec` argument

- `design::bandpass` its `spec` argument

- `design::notch` its `spec` argument
