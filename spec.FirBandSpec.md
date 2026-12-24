# FirBandSpec

Sets the length, the band, and the window of a band-pass or band-stop FIR.

Header <damp/filters/fir.hpp>, Category Filter specs

## Description

The edges are the middles of the two transition bands, where the gain is about 1/2 (−6 dB). `FirSpec` gives the attenuation and the transition width of each window.

```cpp
constexpr double kTs = 1e-3;
constexpr auto   kStop = design::fir<64>(design::FirBandSpec{.taps = 101, .lower = 45.0, .upper = 55.0, .type = design::FirType::Bandstop}, kTs);
```

## Fields

```cpp
design::FirBandSpec{.taps = …, .lower = …, .upper = …, .type = …, .window = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.taps` | `size_t` | The number of taps N, 1 to MaxTaps. A Bandstop needs an odd number, and `design::fir` makes an even one odd. |
| `.lower` | `T` | [Hz] The lower edge of the band, > 0. |
| `.upper` | `T` | [Hz] The upper edge of the band, above the lower one and below Nyquist. |
| `.type` | `FirType` | Bandpass, the default, or Bandstop. |
| `.window` | `FirWindow` | Rectangular, Hann, Hamming (the default), or Blackman. |

## Designs

- `design::fir` its `fir_band_spec` argument
