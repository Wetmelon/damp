# Filters

Signal filters, from one pole to cascades and FIRs, and the loops that lock onto a sine.

A filter is designed once, at its sample time, and runs with `step(x)` once per sample: `design::notch({.center = 50.0, .Q = 5.0}, kTs)` gives the coefficients, and `Law<kNotch, float>` runs them as constants of its type. Design in double and run in float: the IIR filters run as sections, which keep their gain at DC in float far below the sample rate. The same design call without `kTs` gives the filter in s, to analyze a loop with, and `set_gains` on the runtime itself retunes a filter while it runs.

Which filter for which job. To smooth a noisy reading, a first-order low-pass, `lowpass_1st`, the RC filter or the EMA, or a steeper `lowpass_2nd` or Butterworth `lowpass<N>`. To remove an offset or a slow drift, a high-pass, `highpass_1st`, the DC blocker. To remove mains hum at 50 or 60 Hz, a `notch`, or a `MovingAverage` one period of the hum long, which removes its harmonics too. To keep a mechanical resonance out of a loop, a `notch` on it, which `set_gains` moves when the resonance moves. To keep one band, a `bandpass`. To run a filter you have as coefficients in z, `second_order_sections`.

On a window of samples: `fir` designs a filter with a linear phase, which delays every frequency alike; `MovingAverage` averages the last n samples, `MedianFilter` drops a spike, and `Delay` holds a signal for whole samples. To lock onto a sine, a grid's phase and frequency, or a motor's, from one phase or three: a `pll`, or `sogi_fll` for a tone whose frequency you know only roughly.

- First order: First-order low-pass and high-pass sections, and the conversion of a first-order model of your own. (3 functions, 1 runtime)

- Biquads and cascades: Second-order low-pass, high-pass, band-pass, notch, peaking, shelving, and all-pass sections, and the cascades of higher-order designs. (11 functions, 3 runtimes)

- FIR and averages: FIR designs, adaptive FIR, moving averages, medians, and delays. (1 function, 5 runtimes)

- PLLs and tones: Phase- and frequency-locked loops, quadrature generators (SOGI), and the amplitude and harmonics of a tone. (4 functions, 9 runtimes)

## First order

First-order low-pass and high-pass sections, and the conversion of a first-order model of your own.

Its example and every page of First order are on its topic page.

## Biquads and cascades

Second-order low-pass, high-pass, band-pass, notch, peaking, shelving, and all-pass sections, and the cascades of higher-order designs.

Its example and every page of Biquads and cascades are on its topic page.

## FIR and averages

FIR designs, adaptive FIR, moving averages, medians, and delays.

Its example and every page of FIR and averages are on its topic page.

## PLLs and tones

Phase- and frequency-locked loops, quadrature generators (SOGI), and the amplitude and harmonics of a tone.

Its example and every page of PLLs and tones are on its topic page.
