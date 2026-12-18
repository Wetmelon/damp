# FirSpec

Sets the length, the cutoff, and the window of a low-pass or high-pass FIR.

Header <damp/filters/fir.hpp>, Category Filter specs

## Description

`cutoff` is the middle of the transition band, where the gain is about 1/2 (−6 dB), not −3 dB as for an IIR filter. The window sets the attenuation of the stopband. The window and the number of taps N set the width of the transition band:

| Window | Stopband attenuation | Transition width [Hz] |
| --- | --- | --- |
| Rectangular | 21 dB | 0.9 / ((N − 1)·Ts) |
| Hann | 44 dB | 3.1 / ((N − 1)·Ts) |
| Hamming | 54 dB | 3.3 / ((N − 1)·Ts) |
| Blackman | 75 dB | 5.6 / ((N − 1)·Ts) |

For example, a Hamming low-pass at 1 kHz with a 100 Hz wide transition needs 34 taps.

## Fields

```cpp
design::FirSpec{.taps = …, .cutoff = …, .type = …, .window = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.taps` | `size_t` | The number of taps N, 1 to MaxTaps. More taps narrow the transition and add delay, (N − 1)/2 samples. A Highpass needs an odd number, and `design::fir` makes an even one odd. |
| `.cutoff` | `T` | [Hz] The cutoff, where the gain is about 1/2, > 0 and below Nyquist. |
| `.type` | `FirType` | Lowpass, the default, or Highpass. |
| `.window` | `FirWindow` | Rectangular, Hann, Hamming (the default), or Blackman. |

## Designs

- `design::fir` its `fir_spec` argument
