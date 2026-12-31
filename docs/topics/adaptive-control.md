One design holds for one plant. When a payload, a speed, or a temperature moves the plant far from its model, the law's gains have to move too. Which way fits depends on whether you can measure what changes.

| What changes the plant | What to use |
| --- | --- |
| A variable you measure, such as a speed or a pressure | [`design::schedule`](design.schedule.html): a design at each point of a grid, all made ahead |
| Something you do not measure, such as a payload | [`design::adaptive`](design.adaptive.html): the design made again, on a model estimated while the loop runs |
| The plant's own state, on a nonlinear plant | [`design::adaptive`](design.adaptive.html), on the plant linearized again where it is |

The law of a schedule takes the variable with `set_schedule(p)` before its `step`. It interpolates the gains of a PID, an LQ law, or a filter, and the command stays continuous as they move. Two MPCs have no design between them, so a table of `design::mpc` runs the one nearest.

[`design::adaptive`](design.adaptive.html) takes your design as a function of the plant, and its law makes the design again when you call `set_plant(plant)`, with a model linearized or identified at run time. The limits in force, the last command, and the estimates stay, and a plant whose design fails changes nothing.

An adaptive law needs a model to follow. These find one while the loop runs:

| What you want | What to run | Where it goes |
| --- | --- | --- |
| A gain and a time constant that drift in service | [`FirstOrderPlantEstimator`](runtime.FirstOrderPlantEstimator.html) | Its `model()` to `design::pid` |
| Masses, frictions, and other physical parameters of a plant with several states, inputs, or outputs, that change in service | [`design::parameter_estimator`](design.parameter_estimator.html), on the function that makes the model of them | Its `parameters()` to `set_plant` on a [`design::adaptive`](design.adaptive.html) law, designed on the same function |
| To know when the plant has moved, and when to apply an estimate | A [`ParameterDriftMonitor`](runtime.ParameterDriftMonitor.html), and an [`AdaptationGate`](runtime.AdaptationGate.html) | `set_plant` on a [`design::adaptive`](design.adaptive.html) law, or `set_gains` with a design of your own |

An `AdaptationGate` stands between an estimate and the law. Call it once a period. It allows a set of parameters that is confident, within the largest step you expect, settled, and worth a new design. The settled rule matters after a step of a parameter, such as a payload: on the way to the new value the confidence is high already, and each value between is wrong.

An estimate is only as good as the loop's motion: a constant command at steady state says nothing about the plant. Check `valid()`, which says the estimate is physically plausible, and `confidence()` before you act on one. Without motion an estimate can also drift: at rest a loop's command carries little but the reading's noise. A `design::adaptive` law that followed it would be designed for a plant that is not there. `examples/control/adaptive_cart/` shows it on a mass, and the gate that keeps it out of the law.

A load that the model leaves out reads as a parameter, and no less confidently than the right one: a slope or a dry friction reads as mass. Give `design::parameter_estimator` an [`InputDisturbance`](option.InputDisturbance.html) beside its `ParameterWalk`, and it estimates the load too. The law keeps the plain model, as its integrator takes the load up.

A model fitted to a test, before the loop runs, is under [System identification](topic.system-identification.html).
