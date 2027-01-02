# Filters

Filters for a signal, from a first-order low-pass to a FIR, and loops that lock onto a sine.

## Overview

A filter is designed once, at its sample time, and runs with `step(x)` once per sample: `design::notch({.center = 50.0, .Q = 5.0}, kTs)` gives the coefficients, and `Law<kNotch, float>` runs them as constants of its type. Design in double and run in float: the IIR filters run as sections, which keep their gain at DC in float far below the sample rate. The same design call without `kTs` gives the filter in s, to analyze a loop with, and `set_gains` on the runtime itself retunes a filter while it runs.

| What you want | What to use |
| --- | --- |
| A noisy reading smoothed | `lowpass_1st`, the RC filter or the EMA, or a steeper `lowpass_2nd` or Butterworth `lowpass<N>` |
| An offset or a slow drift removed | `highpass_1st`, the DC blocker |
| Mains hum at 50 or 60 Hz removed | A `notch`, or a `MovingAverage` one period of the hum long, which removes its harmonics too |
| A mechanical resonance kept out of a loop | A `notch` on it, which `set_gains` moves when the resonance moves |
| One band kept | A `bandpass` |
| A filter you have as coefficients in z | `second_order_sections` |
| A linear phase, which delays every frequency alike | `fir` |
| The average of the last n samples | `MovingAverage` |
| A spike dropped | `MedianFilter` |
| A signal delayed by whole samples | `Delay` |
| The phase and the frequency of a sine, a grid's or a motor's, from one phase or three | A `pll`, or `sogi_fll` for a tone whose frequency you know only roughly |

## Topics

- First order: First-order low-pass and high-pass filters: an RC filter, an exponential average, or a DC block. (3 functions, 1 runtime)

- Biquads and cascades: Second-order filters, such as a notch, a band-pass, or an equalizer section, and steeper filters built from them. (11 functions, 3 runtimes)

- FIR and averages: FIR filters with linear phase or with weights that adapt, moving averages, medians, and delays. (1 function, 5 runtimes)

- PLLs and tones: Lock onto a sine, such as a grid's voltage, to get its phase and frequency, and measure a tone's amplitude and harmonics. (4 functions, 9 runtimes)

## First order

First-order low-pass and high-pass filters: an RC filter, an exponential average, or a DC block.

Its example and every page of First order are on its topic page.

## Biquads and cascades

Second-order filters, such as a notch, a band-pass, or an equalizer section, and steeper filters built from them.

Its example and every page of Biquads and cascades are on its topic page.

## FIR and averages

FIR filters with linear phase or with weights that adapt, moving averages, medians, and delays.

Its example and every page of FIR and averages are on its topic page.

## PLLs and tones

Lock onto a sine, such as a grid's voltage, to get its phase and frequency, and measure a tone's amplitude and harmonics.

Its example and every page of PLLs and tones are on its topic page.
