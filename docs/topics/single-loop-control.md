A single loop has one input and one reading, and its law is tuned from what you know of the plant. Start with a PID, the law for most loops.

| What you have | What to use |
| --- | --- |
| A temperature, a speed, a pressure, or a level to hold | [`design::pid`](design.pid.html) |
| A sine at a known frequency, such as a grid current in a stationary frame | [`design::pr`](design.pr.html), with a resonator per harmonic under `Harmonics` |
| A model of the plant, and a loop to shape at a crossover you choose | [`design::lead`](design.lead.html), [`lag`](design.lag.html), or [`lead_lag`](design.lead_lag.html) |
| A plant you know only by its order and its input's gain | [`design::adrc`](design.adrc.html), whose observer estimates the rest and cancels it |
| A dead time longer than the plant's lag, on a stable plant | [`design::smith_predictor`](design.smith_predictor.html), which takes the dead time out of the feedback |
| A periodic disturbance and its harmonics | [`design::repetitive`](design.repetitive.html), added to any of these laws |
| An outer loop around an inner one | [`design::cascade`](design.cascade.html) |
| One actuator shared by a normal law, an experiment, and a backup | [`SwitchedController`](runtime.SwitchedController.html) |

A PID starts from a model and a rule. The model is what a test gives you, and the rule turns it into gains:

| What you have | Rule for `design::pid` |
| --- | --- |
| A step test: an `FOPDT`, which [`design::fit_fopdt`](design.fit_fopdt.html) fits to the log | `SIMC{}`, tight control at a closed-loop time constant τc of the loop's dead time, `SIMC{.tau_c}` with a larger τc, slower and more robust, or `AMIGO` with nothing to choose |
| A relay test: an `Ultimate`, from [`design::relay_test`](design.relay_test.html) | `LoopShape{.phase_margin}`, or `AMIGO` when the test also gave the static gain |
| A sine sweep: the table of a [`FrequencyResponseEstimator`](runtime.FrequencyResponseEstimator.html) | `LoopShape{.crossover, .phase_margin}`, for a crossover between two of the measured frequencies |
| The plant, as a `StateSpace` or a `TransferFunction` | `LoopShape{.crossover, .phase_margin}`, where the design certifies the loop as it runs |

A `constexpr` design deploys as `static constinit Law<kRes, float> law;`, and the interrupt ticks `u = law.step(r, y)`. A design made at start-up, from a test the target ran, deploys as a `PIDController`, as in the example below. The folder [examples/control/pid](examples/control/pid/) runs one through a SIL, and its [derivation](examples/control/pid/pid_derivation.md) says where the bands it checks come from.

Every law here takes its limits as options of the same call: `ActuatorLimits` on the command and `ActuatorRateLimits` on its rate. The law clamps its command into them and holds its memory against the clamp, so an integral or a resonator does not wind up. A clamp after the law, which it cannot see, is reported with `back_calculate(u_sat)`, and `track(u, r, y)` takes the place of `step` while another source drives the plant ([Bumpless transfer](guide.html#bumpless-transfer) says which laws then start from `u`). `InputDelay` gives the loop's delay to the designs that take a plant, and `OperatingPoint` the point a test ran at, so the law reads and returns absolute values. The [Guide](guide.html) explains each of these once for every law.

For a plant with several states to feed back, inputs that move the same outputs, or an unstable plant such as a pendulum, go to [State feedback](topic.state-feedback.html). [MPC](topic.model-predictive-control.html) plans the command under limits on outputs and states, where a SISO law can only clamp it.
