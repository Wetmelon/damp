A law and what goes around it, a second law, a filter, or a map, deploy as one [`Law`](runtime.Law.html) with one `step`. Where a stage after the law changes its command, the actuator's limits go to the whole and not to the law. Each part's memory is held against them, so none winds up behind a clamp it cannot see.

| What you want | What to use |
| --- | --- |
| An outer loop around an inner one, such as a speed loop around a current loop | [`design::cascade`](design.cascade.html), with [`design::close_loop`](design.close_loop.html) for the model that the outer law is designed on |
| A setpoint smoothed ahead of the law | [`design::prefilter`](design.prefilter.html) |
| A notch, a low-pass, or a lead on the law's command | [`design::series`](design.series.html) |
| A disturbance observer, a repetitive controller, or a resonant term beside the law | [`design::augment`](design.augment.html) |
| A feedforward of the reference | [`design::feedforward`](design.feedforward.html) |
| An actuator with a dead zone, or a gain that varies over its range | [`design::actuator_map`](design.actuator_map.html) |
| A part of its own for each command or reference of the law | [`design::per_channel`](design.per_channel.html), inside the calls above |

[`design::cascade`](design.cascade.html) runs an outer law around an inner one, each of any kind and any number of inputs, as one `Law`: the outer law's commands are the inner law's references. Design the outer law on the closed inner loop that [`design::close_loop`](design.close_loop.html) returns, and give the cascade that loop. It runs each law at its period, and while the inner law is on a limit, on its command or on a state or an output, the outer law holds where the inner loop is, so neither winds up. A [`Separation`](option.Separation.html) refuses a cascade whose inner loop is not some times faster than its outer one.

[`design::prefilter`](design.prefilter.html) puts a filter on a law's reference, and the two deploy as one `Law` with the contract of any law. The filter is outside the feedback loop, so it shapes the answer to a setpoint and leaves the margins and the answer to a load as they are.

[`design::series`](design.series.html) puts a filter on a law's command, such as a notch at a resonance of the plant, and the actuator's limits after it. The law is held against that clamp through the filter, so it does not wind up. Behind a filter that rings, a low-pass with a Q above 1, give the law a tracking time of `Q/(π·f_c)` or more, or none. Give the `ActuatorLimits` to `design::series` and not to the law: the plant gets the filter's output. This filter is inside the feedback loop, so tune the law with it, as a `MeasurementFilter` of `design::pid`.

[`design::augment`](design.augment.html) adds controllers that run beside a law to its command, a disturbance observer, a repetitive controller, or a PR at a harmonic, and clamps the sum. Each part is told of its own share of what the clamp cut off, so none winds up. Give the `ActuatorLimits` to `design::augment` and not to the parts. The terms are in the feedback loop, so its margins are not the law's own: `design::loop_margins` measures them, for every term but a repetitive controller.

[`design::feedforward`](design.feedforward.html) adds a gain on the reference, or a filter of it, to a law's command, and clamps the sum. A step of the reference then moves the actuator at once, and the law's margins and its answer to a disturbance stay its own. Give the `ActuatorLimits` to `design::feedforward` and not to the law.

[`design::actuator_map`](design.actuator_map.html) goes last, where the actuator has a dead zone or a gain that varies over its range. The law asks in its own unit, such as a flow, and the tick returns the actuator's command, such as a coil current. The limits are the actuator's, in its own unit, and the law is told what the actuator gives there, so its integral holds. The [proportional valve example](https://github.com/Wetmelon/damp/tree/main/examples/control/proportional_valve) moves a hydraulic cylinder this way.

On a law with several commands or references, [`design::per_channel`](design.per_channel.html) lists one part for each: a filter per command for `design::series`, one per reference for `design::prefilter`, and a curve or a dead zone per command for `design::actuator_map`. `design::Through{}` leaves a channel as it is, and costs nothing. `design::feedforward` takes a matrix there, a row for each command and a column for each reference. Each command is clamped on its own, and the law is told of all of them at once.

| On a law with | One channel | Several |
| --- | --- | --- |
| `design::series` | `series(law, notch, limits)` | `series(law, per_channel(notch, Through{}), limits)` |
| `design::prefilter` | `prefilter(law, smooth)` | `prefilter(law, per_channel(smooth, smooth))` |
| `design::actuator_map` | `actuator_map(law, curve, zone, limits)` | `actuator_map(law, per_channel(curve, curve), per_channel(zone, Through{}), limits)` |
| `design::feedforward` | `feedforward(law, 2.0, limits)` | `feedforward(law, Matrix{{2.0, 0.0}, {0.1, 1.5}}, limits)` |
