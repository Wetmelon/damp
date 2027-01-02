# SecondOrderSpec

Sets the cutoff and the quality factor of a second-order low-pass or high-pass.

Header <damp/filters/iir_design.hpp>, Category Filters

## Description

The gain at the cutoff is Q: −3 dB at the default, 1/√2, which is the Butterworth response. Above 1/√2 the filter resonates near the cutoff. The damping ratio is ζ = 1/(2Q).

## Fields

```cpp
design::SecondOrderSpec{.cutoff = …, .Q = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.cutoff` | `T` | [Hz] The cutoff ω₀/2π, > 0 and below Nyquist where the design is sampled. |
| `.Q` | `T` | The quality factor, > 0; left out, 1/√2, the Butterworth response. |

## Example call

```cpp
constexpr auto kRes = design::lowpass_2nd(design::SecondOrderSpec{.cutoff = …, .Q = …}, kTs);
```

## Designs

- `design::highpass_2nd` its `spec` argument

- `design::lowpass_2nd` its `spec` argument
