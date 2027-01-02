# Biquads and cascades

Second-order filters, such as a notch, a band-pass, or an equalizer section, and steeper filters built from them.

## Overview

A biquad is a second-order section: two poles, two zeros, and five coefficients. Each shape is one design at its sample time, and each runs as a `Biquad`: `lowpass_2nd` and `highpass_2nd` with a Q you set (1/√2 is the Butterworth response), `notch` to remove a mechanical resonance or mains hum at 50 or 60 Hz, `bandpass` to keep one band, `allpass` to shift the phase and keep the gain, and `peaking`, `lowshelf`, and `highshelf` to boost or cut a band, as an equalizer does. `design::to_coeffs` converts a second-order model of your own.

A filter of order 3 or more runs as sections in series, a `BiquadCascade`, never as one difference equation, whose rounded coefficients move the poles next to z = 1 far from their places. `lowpass<N>` and `highpass<N>` design a Butterworth of any order as sections. `LowPass` runs the low-pass, its order in its type, and a cascade runs the same result to retune one section at a time: `BiquadCascade cascade{design::lowpass<6>({.cutoff = fc}, kTs)}`. The high-pass runs as a cascade.

`second_order_sections` factors any filter in z into sections (SOS), such as the `[b, a]` of MATLAB®'s or SciPy's `ellip` or `cheby1`. Sections of your own, a notch and a low-pass for example, make a cascade from an array of them, in the order they run.

Design in double and run in float: every section keeps its gain at DC and its poles in float, down to a cutoff or a center of about 5e-5 of the sample rate, below which a design in float is refused. Deploy a design made at compile time as `Law<kRes, float>`, its coefficients constants of the type. On the runtime itself, or on `Law<kRes, float>::Tunable`, `set_gains` installs a new design and keeps the delay line, so a notch can follow a resonance that moves; a cascade's `set_section` retunes one section. For one pole, a smoother or a DC blocker, a first-order section costs less.

## Example

```cpp
// A drive's speed loop runs at 16 kHz. The machine's frame rocks at 14 Hz and its coupling twists at 320 Hz:
// a notch on each mode, in series on the torque command, keeps the loop from exciting them
constexpr double kTs = 1.0 / 16000.0;                                         // [s]
constexpr auto   kFrame = design::notch({.center = 14.0, .Q = 1.5}, kTs);     // 14 Hz, 9.3 Hz wide
constexpr auto   kCoupling = design::notch({.center = 320.0, .Q = 4.0}, kTs); // 320 Hz, 80 Hz wide

// Check a design before it runs: its section as a model in z, H(e^{jω}), is 0 at the frame's mode
constexpr double kAtFrame = 2.0 * damp::numbers::pi_v<double> * 14.0 * kTs; // ω [rad/sample]

constexpr auto kFrameGain = eval_frf(
    kFrame.to_state_space(), damp::complex<double>{damp::cos(kAtFrame), damp::sin(kAtFrame)}
);

// The two notches as one cascade, in float. Each passes DC with a gain of 1, so the loop's gain at DC stays
// as it was, though the frame's notch sits a thousandth of the sample rate above DC
constinit BiquadCascade<2, float> notches{damp::array{kFrame.as<float>(), kCoupling.as<float>()}};

float filtered(float torque_command) {
    return notches.step(torque_command); // once per tick: the frame's notch, then the coupling's
}

// The frame's mode moves with the load: retune its section alone, which keeps its delay line
bool follow_frame(float mode_hz) {
    // false, nothing changed, if refused
    return notches.set_section(0, design::notch({.center = mode_hz, .Q = 1.5f}, static_cast<float>(kTs)));
}
```

## Designs

| Design | What it does |
| --- | --- |
| `lowpass_2nd` | Designs a second-order low-pass with a quality factor you set, which rolls off at 40 dB per decade above its cutoff. |
| `highpass_2nd` | Designs a second-order high-pass with a quality factor you set, which removes the DC part and the slow drift of a signal. |
| `notch` | Designs a notch, which removes a narrow band around one frequency. |
| `bandpass` | Designs a second-order band-pass, which passes a band around one frequency and rejects DC and high frequencies. |
| `lowpass` | Designs a Butterworth low-pass, the filter with the flattest passband for its order. |
| `highpass` | Designs a Butterworth high-pass of any order as a cascade of second-order sections. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `Biquad` | Runs a second-order IIR section, such as a notch or a band-pass. |
| `BiquadCascade` | Runs an IIR filter of any order as second-order sections in series. |
| `LowPass` | Runs a Butterworth low-pass of order N, as second-order sections in series. |

## More functions

| Function | What it does |
| --- | --- |
| `peaking` | Designs a peaking section, which boosts or cuts a band around one frequency. |
| `lowshelf` | Designs a low shelf, which boosts or cuts every frequency below a corner. |
| `highshelf` | Designs a high shelf, which boosts or cuts every frequency above a corner. |
| `allpass` | Designs a second-order all-pass, which shifts the phase around one frequency and leaves the gain at 1. |
| `second_order_sections` | Factors a discrete filter of any order into second-order sections (SOS), which run it accurately in float. |

## Specs

| Spec | What it does |
| --- | --- |
| `CutoffSpec` | Sets the cutoff of a first-order filter or a Butterworth filter. |
| `SecondOrderSpec` | Sets the cutoff and the quality factor of a second-order low-pass or high-pass. |
| `ResonanceSpec` | Sets the center and the quality factor of a notch, a band-pass, or an all-pass. |
| `EqualizerSpec` | Sets the frequency, the gain, and the quality factor of a peaking or shelving section. |

Its designs take others too, which several topics share: they are under options and specs.
