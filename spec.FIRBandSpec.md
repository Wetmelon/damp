# FIRBandSpec

Sets the length, the band, and the window of a band-pass or band-stop FIR.

Header <damp/filters/fir.hpp>, Category Filters

## Description

The edges are the middles of the two transition bands, where the gain is about 1/2 (−6 dB). `FIRSpec` gives the attenuation and the transition width of each window.

```cpp
constexpr double kTs = 1e-3;
constexpr auto   kStop = design::fir<64>(
    design::FIRBandSpec{.taps = 101, .lower = 45.0, .upper = 55.0, .type = design::FIRType::Bandstop}, kTs);
```

## Fields

```cpp
design::FIRBandSpec{.taps = …, .lower = …, .upper = …, .type = …, .window = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.taps` | `size_t` | The number of taps N, 1 to MaxTaps. A Bandstop needs an odd number, and `design::fir` makes an even one odd. |
| `.lower` | `T` | [Hz] The lower edge of the band, > 0. |
| `.upper` | `T` | [Hz] The upper edge of the band, above the lower one and below Nyquist. |
| `.type` | `FIRType` | Bandpass, the default, or Bandstop. |
| `.window` | `FIRWindow` | Rectangular, Hann, Hamming (the default), or Blackman. |

## Designs

- `design::fir` its `fir_band_spec` argument
