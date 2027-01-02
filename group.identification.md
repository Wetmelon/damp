# Identification

Find a plant's model from a test on it, and the test signals to use.

## Overview

Identification gives a design the model it needs, from the plant itself. The path has four steps: excite the plant with a test signal, measure its response, fit a model to the measurement, and design the law from the model. Every step runs on the target, in float, with the same designs and ticks as the rest of Damp, so a commissioning routine can tune its own loop.

A test signal goes on top of the command that holds the plant at its operating point, `u = u_op + excitation.step()`: a `Step` for a step response, a `PRBS` or a `Chirp` for online estimation, and a `SteppedSine` or a `MultiSine` for a frequency response. Three measurements come from them, and a fourth, a free vibration, needs no signal at all. A step test records the time, the command, and the output. A relay test, `design::relay_test`, runs in place of the controller and measures the plant's ultimate gain and period. A `FrequencyResponseEstimator`, designed from the sine's own spec, measures the magnitude, the phase, and the coherence at each frequency.

Each measurement has its model and its design:

| Measurement | Model | Design |
| --- | --- | --- |
| A step record | `design::fit_fopdt`: a gain, a dead time, and a time constant, an `FOPDT` | `design::pid` with `SIMC` or `AMIGO`, about the point the test started from |
| A relay test | `Ultimate{.Ku, .Tu}`, with `.K` from a biased relay | `design::pid` with `LoopShape`, or with `AMIGO` where `.K` is given |
| A frequency response | The table itself, `table()` | `design::pid` with `LoopShape`, for a crossover inside the table |
| A frequency response | `design::extract_modes`: its resonances | `design::notch` |
| A free vibration, after a move or a push | `design::fit_ring_down`: a mode's natural frequency and damping ratio | `design::input_shaper`, or `design::notch` |
| A running loop's frequency response | `design::margins_from_frf`: its margins | A check of the law you have |
| Steady speeds and their forces | `design::fit_friction`: a Stribeck curve | `stribeck_force`, as feedforward |

relay_autotune retunes a heater's PI from a relay test at commissioning, with the call and the margins its compile-time design used. resonance_notch finds an axis's resonance and notches it.

Online, while the loop runs, `RLS` fits any linear regression. The estimators of Adaptive control feed a law that is designed again: `design::parameter_estimator` finds the masses and the frictions of a model you wrote, and `FirstOrderPlantEstimator` gives a first-order plant's gain and time constant, with `model()` the same `FOPDT` for `design::pid`. `ParameterDriftMonitor` says when the plant has moved from its model, and `AdaptationGate` decides whether a new estimate is safe to apply.

## Topics

- System identification: Fit a model to a step test, a relay test, or a frequency response, fit friction, and fit parameters by recursive least squares while the loop runs. (11 functions, 4 runtimes)

- Test signals: Steps, ramps, impulses, chirps, binary sequences, and sines to test a plant with. (10 functions, 8 runtimes)

## System identification

Fit a model to a step test, a relay test, or a frequency response, fit friction, and fit parameters by recursive least squares while the loop runs.

Its example and every page of System identification are on its topic page.

## Test signals

Steps, ramps, impulses, chirps, binary sequences, and sines to test a plant with.

Its example and every page of Test signals are on its topic page.
