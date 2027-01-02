# design::fir

Designs a FIR filter with linear phase by the window method.

Header <damp/filters/fir.hpp>, Category FIR and averages

## Overview

It delays every frequency by the same $(N - 1)/2$ samples, $N$ being the number of taps, so a signal in the passband keeps its shape.

## Example

```cpp
constexpr double kTs = 1e-3;
constexpr auto   kFir = design::fir<64>({.taps = 31, .cutoff = 100.0}, kTs); // 100 Hz low-pass at 1 kHz
static constinit Law<kFir, float> fir; // each tick: y = fir.step(x);
```

## Description

- `design::fir<MaxTaps>(fir_spec, Ts);`: Designs a low-pass or a high-pass FIR from its cutoff.

```cpp
template<size_t MaxTaps, typename T = double>
constexpr FIRResult<MaxTaps, T> design::fir(const FIRSpec<T>& spec, T Ts);
```

This form designs a low-pass, the default, or a high-pass. The gain is exactly 1 at DC for a low-pass and at Nyquist for a high-pass. A high-pass needs an odd number of taps: an even number becomes the next odd one, or the one below where `MaxTaps` leaves no room. `taps` in the result says how many it has.

The result's `to_state_space()` is the filter as a discrete model, for its frequency response on the host: `analysis::bode(kFir.to_state_space(), omega)`.

- `design::fir<MaxTaps>(fir_band_spec, Ts);`: Designs a band-pass or a band-stop FIR from the two edges of its band.

```cpp
template<size_t MaxTaps, typename T = double>
constexpr FIRResult<MaxTaps, T> design::fir(const FIRBandSpec<T>& spec, T Ts);
```

The gain is exactly 1 at the middle of the band for a band-pass and at DC for a band-stop. A band-stop needs an odd number of taps, as a high-pass does.

```cpp
constexpr double kTs = 1e-3;
constexpr auto   kBand = design::fir<64>(design::FIRBandSpec{.taps = 51, .lower = 50.0, .upper = 150.0}, kTs);
static constinit Law<kBand, float> band; // each tick: y = band.step(x);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `MaxTaps` | template argument, `size_t` | The most taps the result can hold. `Law<kRes, T>` stores only the taps of the design. |
| `fir_spec` | `FIRSpec<T>` | The number of taps, the cutoff [Hz], Lowpass or Highpass, and the window. |
| `fir_band_spec` | `FIRBandSpec<T>` | The number of taps, the edges of the band [Hz], Bandpass or Bandstop, and the window. |
| `Ts` | `T` | The sample time [s], finite and positive. |

## Output arguments

The taps, their number, and the sample time (`FIRResult`).

- `FIRResult`: Holds the taps of a FIR filter, which `FIRFilter` runs.

b[0] multiplies the newest sample. To run taps of your own, set `b`, `taps`, and `Ts`, with `success` true and `status` `DesignStatus::ok`.

| Member | Meaning |
| --- | --- |
| `b` | The taps: b[k] multiplies x[n−k], and only the first taps are used. |
| `taps` | The number of taps in use, 1 to MaxTaps. |
| `Ts` | [s] The sample time, > 0. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the design failed. |

#### Functions

- `as<U>();`: Converts the taps to the scalar U.

```cpp
template<typename U>
constexpr FIRResult<MaxTaps, damp::remove_const_t<U>> as() const;
```

- `to_state_space();`: Returns the filter as a discrete state-space model, with the last MaxTaps − 1 inputs as its state.

```cpp
constexpr StateSpace<MaxTaps - 1, 1, 1, T> to_state_space() const;
```

The result runs as `FIRFilter`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | Form | When |
| --- | --- | --- |
| `invalid_sample_time` |  | `Ts` is not finite and positive. |
| `invalid_parameter` | `fir<MaxTaps>(fir_spec, Ts)` | The number of taps is not 1 to `MaxTaps`, the cutoff is not inside (0, Nyquist), or the type is Bandpass or Bandstop. |
| `invalid_parameter` | `fir<MaxTaps>(fir_band_spec, Ts)` | The number of taps is not 1 to `MaxTaps`, an edge is not inside (0, Nyquist), the lower edge is not below the upper one, or the type is Lowpass or Highpass. |
| `singular` | `fir<MaxTaps>(fir_spec, Ts)` | The gain the taps are scaled by is 0 to rounding, as for a high-pass of one tap. |
| `singular` | `fir<MaxTaps>(fir_band_spec, Ts)` | The gain the taps are scaled by is 0 to rounding. |

## Algorithm

The taps are the impulse response of the ideal low-pass, truncated to $N$ taps and multiplied by the window $w[n]$:

$$
h[n] = w[n]\,\frac{\sin\left(2 \pi f_c T_s\,(n - \alpha)\right)}{\pi\,(n - \alpha)},\qquad \alpha = \frac{N - 1}{2}.
$$

A high-pass is $\delta[n - \alpha] - h[n]$, which needs $\alpha$ to be a whole number. A band-pass is the difference of two low-passes, and a band-stop is $\delta[n - \alpha]$ less that band-pass.

## Compare with MATLAB®

Compare with MATLAB®'s `fir1(N - 1, 2 * fc * Ts)`. `matlab::fir1` takes the order and Wn as MATLAB® does.

## References

- "Discrete-Time Signal Processing" (Oppenheim & Schafer), FIR window method
