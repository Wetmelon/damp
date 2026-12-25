This topic fits a model to a plant, from a test you run or while the loop runs. A test is offline: you excite the plant on purpose, and the model it gives goes to a design once. Online estimation runs beside the loop on the data the loop already makes, and its estimate is only as good as that data's excitation.

Which method to use depends on what you want from the model:

| What you want | What to run | Where it goes |
| --- | --- | --- |
| A PID tuned with no model at all | [`design::relay_test`](design.relay_test.html), which needs no tuning of its own and holds the plant near its point | Its `Ultimate` to `design::pid` with `LoopShape`, or with `AMIGO` when an asymmetric relay also measured the static gain |
| A PID on a plant that settles | A step test, fitted with [`design::fit_fopdt`](design.fit_fopdt.html) | Its `FOPDT` to `design::pid` with `SIMC` |
| A resonance | A [`FrequencyResponseEstimator`](runtime.FrequencyResponseEstimator.html), then [`design::extract_modes`](design.extract_modes.html) | `design::notch` |
| A loop's margins, measured | A `FrequencyResponseEstimator` | [`design::margins_from_frf`](design.margins_from_frf.html) |
| Friction | The steady forces of a speed sweep, in [`design::fit_friction`](design.fit_friction.html) | `stribeck_force`, as feedforward |
| A gain and a time constant that drift in service | [`FirstOrderPlantEstimator`](runtime.FirstOrderPlantEstimator.html) | Its `model()` to `design::pid` |
| Masses, frictions, and other physical parameters of a plant with several states, inputs, or outputs, that change in service | [`design::parameter_estimator`](design.parameter_estimator.html), on the function that makes the model of them | Its `parameters()` to `set_plant` on a [`design::adaptive`](design.adaptive.html) law, designed on the same function |
| Other parameters that drift in service | [`RLS`](runtime.RLS.html) on your own regression, with derivatives from a [`StateVariableFilter`](runtime.StateVariableFilter.html) | Your own redesign |
| To know when the plant has moved, and when to apply an estimate | A [`ParameterDriftMonitor`](runtime.ParameterDriftMonitor.html), and an [`AdaptationGate`](runtime.AdaptationGate.html) | `set_plant` on a [`design::adaptive`](design.adaptive.html) law, or `set_gains` with a design of your own |

A `StateVariableFilter` ([`design::state_variable_filter`](design.state_variable_filter.html)) filters the input and the output alike, so the regression's terms stay consistent. Pass the command apart from the readings, `f.step({y}, {u})`, because it is held over the period and they are not.

Every method needs the plant excited: a constant command at steady state carries no information. The signals of the next topic, [Test signals](topic.test-signals.html), go on top of the operating command. Online, check `valid()`, which says the estimate is physically plausible, and the confidence (`confidence()`, or the trace of `state().covariance` on an `RLS`) before you act on an estimate. Without excitation an estimate can also drift: at rest a loop's command carries little but the reading's noise. A `design::adaptive` law that followed it would be designed for a plant that is not there. `examples/control/adaptive_cart/` shows it on a mass, and the gate that keeps it out of the law.

A load that the model leaves out reads as a parameter, and no less confidently than the right one: a slope or a dry friction reads as mass. Give `design::parameter_estimator` an [`InputDisturbance`](option.InputDisturbance.html) beside its `ParameterWalk`, and it estimates the load too. The law keeps the plain model, as its integrator takes the load up.

An `AdaptationGate` stands between an estimate and the law. Call it once a period. It allows a set of parameters that is confident, within the largest step you expect, settled, and worth a new design. The settled rule matters after a step of a parameter, such as a payload: on the way to the new value the confidence is high already, and each value between is wrong.

The fits take fixed-size arrays, so they run on a log on the host, in a `constexpr` design on recorded data, or on the target after a test, in float, as this page's example does: a step test on a heater, its fit, and the PI tuned on it.
