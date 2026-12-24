# Identification

Measuring a plant: its parameters, online or from a test, and the signals that excite it.

Identification gives a design the model it needs, from the plant itself. The path has four steps: excite the plant with a test signal, measure its response, fit a model to the measurement, and design the law from the model. Every step runs on the target, in float, with the same designs and ticks as the rest of Damp, so a commissioning routine can tune its own loop.

A test signal goes on top of the command that holds the plant at its operating point, `u = u_op + excitation.step()`: a `Step` for a step response, a `PRBS` or a `Chirp` for online estimation, and a `SteppedSine` or a `MultiSine` for a frequency response. Three measurements come from them. A step test records the time, the command, and the output. A relay test, `design::relay_test`, runs in place of the controller and measures the plant's ultimate gain and period. A `FrequencyResponseEstimator`, designed from the sine's own spec, measures the magnitude, the phase, and the coherence at each frequency.

Each measurement has its model and its design. `design::fit_fopdt` fits a gain, a dead time, and a time constant to the step record, and `design::pid` tunes on that `FOPDT` with `SIMC` or `AMIGO`, about the point the test started from. A relay test's `Ultimate{.Ku, .Tu}` goes to `design::pid` with `LoopShape`: relay_autotune tunes a heater's PID this way and hands it the loop. `design::extract_modes` finds the resonances of a measured frequency response, and `design::notch` takes one out: resonance_notch does it on an axis. `design::margins_from_frf` reads a measured loop's margins, and `design::fit_friction` fits a Stribeck curve to steady speeds, for `stribeck_force` as feedforward.

Online, while the loop runs, `RLS` fits any linear regression, and `FirstOrderPlantEstimator` gives a first-order plant's gain and time constant, with `model()` the same `FOPDT` for `design::pid`. `ParameterDriftMonitor` says when the plant has moved from its model, and `AdaptationGate` decides whether a new estimate is safe to apply.

- Identification and adaptation: Recursive least squares, first-order plants, friction, the derivatives of a signal for a regression, drift monitoring, relay autotuning, and frequency-response measurement. (12 functions, 7 runtimes)

- Test signals: Steps, ramps, impulses, chirps, binary sequences, and sine sweeps to excite a plant with. (10 functions, 8 runtimes)

## Identification and adaptation

Recursive least squares, first-order plants, friction, the derivatives of a signal for a regression, drift monitoring, relay autotuning, and frequency-response measurement.

Its example and every page of Identification and adaptation are on its topic page.

## Test signals

Steps, ramps, impulses, chirps, binary sequences, and sine sweeps to excite a plant with.

Its example and every page of Test signals are on its topic page.
