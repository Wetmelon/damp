A test signal excites a plant on purpose, for one of the measurements of [Identification and adaptation](topic.identification-and-adaptation.html). Each is a design, `design::step({…}, kTs)` and the like, deployed as a generator whose `step()` returns the next sample. The signal is about 0: add it to the command that holds the plant at its operating point, `u = u_op + excitation.step()`, and keep the sum inside the actuator's limits, since a clipped command is not the one the measurement assumes.

| What you want to measure or do | Signal |
| --- | --- |
| A step response for `design::fit_fopdt` | A [`Step`](runtime.Step.html). With a `settle_rate_tol` it ends once the output has settled |
| Parameters, with an online estimator such as `FirstOrderPlantEstimator` | A [`PRBS`](runtime.PRBS.html), a broad band, its chip on the order of the plant's time constant, or a [`Chirp`](runtime.Chirp.html), which sweeps a band in one pass |
| A frequency response | A [`SteppedSine`](runtime.SteppedSine.html), one frequency at a time, or a [`MultiSine`](runtime.MultiSine.html), all of them at once, each with the `FrequencyResponseEstimator` designed from its own spec |
| An impulse response | An [`Impulse`](runtime.Impulse.html) |
| Take the plant to a test level without a jolt | A [`Ramp`](runtime.Ramp.html) |
| Repeat steps in both directions | A [`StepTrain`](runtime.StepTrain.html) |

Size a test against the plant: an amplitude that stands above the readings' noise and stays in the range where the plant is linear, a length of several settling times, and frequencies in the band the loop works in, below the Nyquist frequency. On a running loop, add the signal at the plant's input, after the controller, to measure the plant or the open loop.
