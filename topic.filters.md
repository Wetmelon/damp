# Filters

IIR and FIR low-pass, high-pass, band-pass, notch, and shelving designs, and the sections, averages, and delays that run them.

## Designs

| Design | What it does |
| --- | --- |
| `lowpass_1st` | Designs a first-order low-pass, which smooths a signal and rolls off at 20 dB per decade above its cutoff. |
| `lowpass_2nd` | Designs a second-order low-pass with a quality factor you set, which rolls off at 40 dB per decade above its cutoff. |
| `lowpass` | Designs a Butterworth low-pass of order 1 to 4, the filter with the flattest passband for its order. |
| `lowpass_sections` | Designs a Butterworth low-pass of any order as a cascade of second-order sections. |
| `highpass_1st` | Designs a first-order high-pass (a washout), which removes the DC part and the slow drift of a signal and passes its fast changes. |
| `highpass_2nd` | Designs a second-order high-pass with a quality factor you set, which removes the DC part and the slow drift of a signal. |
| `highpass_sections` | Designs a Butterworth high-pass of any order as a cascade of second-order sections. |
| `bandpass` | Designs a second-order band-pass, which passes a band around one frequency and rejects DC and high frequencies. |
| `notch` | Designs a notch, which removes a narrow band around one frequency. |
| `fir` | Designs a FIR filter with linear phase by the window method. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `FirstOrderSection` | Runs a first-order IIR section, such as a high-pass (washout) or a low-pass. |
| `Biquad` | Runs a second-order IIR section, such as a notch or a band-pass. |
| `BiquadCascade` | Runs an IIR filter of any order as second-order sections in series. |
| `LowPass` | Runs a low-pass of order N as one difference equation. |
| `FirFilter` | Runs a FIR filter, such as a low-pass with linear phase. |
| `NlmsFilter` | Runs a FIR filter that learns its weights from a desired signal (normalized LMS). |
| `MovingAverage` | Averages the last N samples, which smooths a signal and removes a ripple with its harmonics. |
| `MedianFilter` | Removes spikes from a signal by taking the median of its last N samples. |
| `Delay` | Delays a signal by a whole number of samples. |

## More functions

| Function | What it does |
| --- | --- |
| `peaking` | Designs a peaking section, which boosts or cuts a band around one frequency. |
| `lowshelf` | Designs a low shelf, which boosts or cuts every frequency below a corner. |
| `highshelf` | Designs a high shelf, which boosts or cuts every frequency above a corner. |
| `allpass` | Designs a second-order all-pass, which shifts the phase around one frequency and leaves the gain at 1. |
| `second_order_sections` | Factors a discrete filter of any order into a cascade of second-order sections. |
| `to_coeffs` | Converts a first-order or second-order model to the coefficients of the section that runs it. |

## Specs

| Spec | What it does |
| --- | --- |
| `CutoffSpec` | Sets the cutoff of a first-order filter or a Butterworth filter. |
| `SecondOrderSpec` | Sets the cutoff and the quality factor of a second-order low-pass or high-pass. |
| `ResonanceSpec` | Sets the center and the quality factor of a notch, a band-pass, or an all-pass. |
| `EqualizerSpec` | Sets the frequency, the gain, and the quality factor of a peaking or shelving section. |
| `FirSpec` | Sets the length, the cutoff, and the window of a low-pass or high-pass FIR. |
| `FirBandSpec` | Sets the length, the band, and the window of a band-pass or band-stop FIR. |

These are the ones only this topic's designs take. The rest are under options and specs.
