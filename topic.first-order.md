# First order

First-order low-pass and high-pass filters: an RC filter, an exponential average, or a DC block.

## Overview

A first-order section has one pole and costs a few multiplications a tick. `design::lowpass_1st` smooths a reading: it is the RC filter of an analog front end, and does the job of an exponential moving average (EMA). Its cutoff is fc = 1/(2πτ) for a time constant τ, and above it the gain falls at 20 dB per decade. `design::highpass_1st` is its mirror, a washout or a DC blocker: it removes the offset and the slow drift of a signal and passes what changes faster than its cutoff, to AC-couple a reading or to take a perturbation from an operating point.

Each design takes the cutoff in Hz and the sample time, `design::lowpass_1st({.cutoff = 20.0}, kTs)`, and gives the coefficients that `FirstOrderSection` runs. The same call without `kTs` gives the filter in s, a transfer function to analyze a loop with. A first-order model of your own, such as a lead, a lag, or a sensor's filter from its datasheet, becomes a section with `design::to_coeffs`, from a `StateSpace` or a `TransferFunction` in s and the sample time; its second-order forms give a `Biquad`.

Deploy a design made at compile time as `Law<kRes, float>`, its coefficients constants of the type. A cutoff chosen at start-up or at run time is a design in float, which `FirstOrderSection`'s `set_gains` installs while the output carries on from where it was. In float the section holds its gain at DC to a few ulps, down to a cutoff of about fs/10⁷. For a steeper roll-off, a resonance, or a null, use a second-order section: Biquads and cascades.

## Example

```cpp
// A 2 kHz loop reads a phase current through a shunt amplifier, which adds noise and an offset of its own
constexpr double kTs = 1.0 / 2000.0; // [s]

// Smoothing: a one-pole low-pass (an RC filter, an exponential moving average) with a time constant τ
constexpr double kTau = 5e-3;                                                // [s]
constexpr double kCutoff = 1.0 / (2.0 * damp::numbers::pi_v<double> * kTau); // [Hz] fc = 1/(2πτ), about 32 Hz
constexpr auto   kSmooth = design::lowpass_1st({.cutoff = kCutoff}, kTs);

// The same filter without Ts is 1/(τs + 1) in s, to analyze a loop with
constexpr auto kSmoothS = design::lowpass_1st({.cutoff = kCutoff});

// A DC blocker: a first-order high-pass (a washout) at 0.5 Hz removes the offset and passes the 50 Hz current
constexpr auto kDcBlock = design::highpass_1st({.cutoff = 0.5}, kTs);

// On the target, in float: the coefficients are constants of the type, and each tick is one step
constinit Law<kSmooth, float>  smooth;
constinit Law<kDcBlock, float> dc_block;

float smoothed(float raw) {
    return smooth.step(raw);
}
float ac_part(float raw) {
    return dc_block.step(raw);
}

// A cutoff chosen at run time: a design in float, whose coefficients set_gains installs in place
constinit FirstOrderSection<float> adjustable{design::lowpass_1st({.cutoff = 50.0f}, static_cast<float>(kTs))};

bool set_cutoff(float fc) {
    // false, nothing changed, at or past Nyquist
    return adjustable.set_gains(design::lowpass_1st({.cutoff = fc}, static_cast<float>(kTs)));
}
```

## Designs

| Design | What it does |
| --- | --- |
| `lowpass_1st` | Designs a first-order low-pass, which smooths a signal and rolls off at 20 dB per decade above its cutoff. |
| `highpass_1st` | Designs a first-order high-pass (a washout), which removes the DC part and the slow drift of a signal and passes its fast changes. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `FirstOrderSection` | Runs a first-order IIR section, such as a high-pass (washout) or a low-pass. |

## More functions

| Function | What it does |
| --- | --- |
| `to_coeffs` | Converts a first-order or second-order model to the coefficients of the section that runs it. |

## Specs

| Spec | What it does |
| --- | --- |
| `CutoffSpec` | Sets the cutoff of a first-order filter or a Butterworth filter. |

Its designs take others too, which several topics share: they are under options and specs.
