This topic fits a model to a plant, from a test you run or while the loop runs. A test is offline: you excite the plant on purpose, and the model it gives goes to a design once. Online estimation runs beside the loop on the data the loop already makes, and its estimate is only as good as that data's excitation. The estimators that an adaptive law follows are under [Adaptive control](topic.adaptive-control.html).

Which method to use depends on what you want from the model:

| What you want | What to run | Where it goes |
| --- | --- | --- |
| A PID tuned with no model at all | [`design::relay_test`](design.relay_test.html), which needs no tuning of its own and holds the plant near its point | Its `Ultimate` to `design::pid` with `LoopShape`, or with `AMIGO` when an asymmetric relay also measured the static gain |
| A PID on a plant that settles | A step test, fitted with [`design::fit_fopdt`](design.fit_fopdt.html) | Its `FOPDT` to `design::pid` with `SIMC` |
| A PID on a plant that is hard to model, such as a flexible axis | A sine sweep into a [`FrequencyResponseEstimator`](runtime.FrequencyResponseEstimator.html) | Its table to `design::pid` with `LoopShape` |
| A resonance | A [`FrequencyResponseEstimator`](runtime.FrequencyResponseEstimator.html), then [`design::extract_modes`](design.extract_modes.html) | `design::notch` |
| A swing or a ringing, on a machine that cannot run a sweep | The machine left to ring after a move or a push, fitted with [`design::fit_ring_down`](design.fit_ring_down.html) | Its `.mode` to [`design::input_shaper`](design.input_shaper.html), or its frequency to `design::notch` |
| A loop's margins, measured | A `FrequencyResponseEstimator` | [`design::margins_from_frf`](design.margins_from_frf.html) |
| Friction | The steady forces of a speed sweep, in [`design::fit_friction`](design.fit_friction.html) | `stribeck_force`, as feedforward |
| Other parameters that drift in service | [`RLS`](runtime.RLS.html) on your own regression, with derivatives from a [`StateVariableFilter`](runtime.StateVariableFilter.html) | Your own redesign |

A `StateVariableFilter` ([`design::state_variable_filter`](design.state_variable_filter.html)) filters the input and the output alike, so the regression's terms stay consistent. Pass the command apart from the readings, `f.step({y}, {u})`, because it is held over the period and they are not.

Every method needs the plant excited: a constant command at steady state carries no information. The signals of the next topic, [Test signals](topic.test-signals.html), go on top of the operating command. Online, check the trace of `state().covariance` on an `RLS` before you act on its estimate.

The fits take fixed-size arrays, so they run on a log on the host, in a `constexpr` design on recorded data, or on the target after a test, in float, as this page's example does: a step test on a heater, its fit, and the PI tuned on it.
