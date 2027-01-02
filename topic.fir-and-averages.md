# FIR and averages

FIR filters with linear phase or with weights that adapt, moving averages, medians, and delays.

## Overview

These filters work on a window of the last N samples: a FIR filter's taps, an average, a median, or a delay line. A FIR filter from `design::fir` has linear phase: it delays every frequency by the same (N − 1)/2 samples, so a pulse or a step keeps its shape through it. A biquad of the same cutoff costs five multiplies where a FIR costs N, and cuts off sharper, but it bends the phase near its corner. Reach for a FIR where the waveform's shape matters, as in a measurement you compare with another, and for a biquad where only the cost and the cutoff do.

| What you have | What to use |
| --- | --- |
| Noise above a cutoff, or a band, to filter with linear phase | A `FIRFilter` on the taps of `design::fir` |
| A ripple at a known frequency and its harmonics, such as a rectifier's DC bus | A `MovingAverage` whose window `comb_notch_window` sets to the ripple's period, which nulls every harmonic for one add and one subtract a tick |
| Spikes, such as an ADC's glitch or a range finder's dropout | A `MedianFilter` of 3 to 9 samples, which removes them where an average would smear them |
| A signal to delay by whole samples | A `Delay`. A delay of the plant goes in the law's design instead, as an `InputDelay` |
| A desired signal to learn from, to identify an impulse response or to cancel an interference | An `NLMSFilter` |

A FIR, an average, and a median each delay what they pass by (N − 1)/2 samples, N odd for a median, so a chain of them delays by the sum. The example below despikes and filters a current, then delays its reference by the chain's delay, so that the two can be compared sample by sample. None of them allocates, and a tick's time is bounded by its window: N multiply-adds for a FIR, an add and a subtract for an average, with a sum of the window once every N ticks, and an insertion sort of N samples for a median.

## Example

```cpp
// A phase current sampled at 10 kHz: 50 Hz, with switching noise at 2.5 kHz and an ADC glitch now and then
constexpr double kTs = 1e-4; // [s]

// A linear-phase low-pass at 500 Hz, 41 taps: it delays every frequency by (41 − 1)/2 = 20 samples
constexpr auto kFir = design::fir<64>({.taps = 41, .cutoff = 500.0}, kTs);

// a glitch of one sample never passes; delays by 1 sample
constinit MedianFilter<3>    despike;
constinit Law<kFir, float>   lowpass;                                    // the taps are constants of the type
constinit MovingAverage<128> mean_square{comb_notch_window(100.0, kTs)}; // i² ripples at 100 Hz: 100 samples null it
// the reference, delayed as the chain delays the current: 1 + 20 samples
constinit Delay<32> align{1 + ((kFir.taps - 1) / 2)};

struct Filtered {
    float current;   // [A] despiked and low-passed
    float reference; // [A] delayed by as much, to compare with it
    float rms;       // [A] over the last half cycle
};

// Once per sample: the current i and the reference r it should follow
Filtered tick(float i, float r) {
    const float clean = lowpass.step(despike.step(i));
    return {clean, align.step(r), damp::sqrt(mean_square.step(clean * clean))};
}
```

## Designs

| Design | What it does |
| --- | --- |
| `fir` | Designs a FIR filter with linear phase by the window method. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `FIRFilter` | Runs a FIR filter, such as a low-pass with linear phase. |
| `MovingAverage` | Averages the last N samples, which smooths a signal and removes a ripple with its harmonics. |
| `MedianFilter` | Removes spikes from a signal by taking the median of its last N samples. |
| `Delay` | Delays a signal by a whole number of samples. |
| `NLMSFilter` | Runs a FIR filter that learns its weights from a desired signal (normalized LMS). |

## Specs

| Spec | What it does |
| --- | --- |
| `FIRSpec` | Sets the length, the cutoff, and the window of a low-pass or high-pass FIR. |
| `FIRBandSpec` | Sets the length, the band, and the window of a band-pass or band-stop FIR. |

Its designs take others too, which several topics share: they are under options and specs.
