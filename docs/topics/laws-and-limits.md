Every design function returns a result: the gains, the limits, and whether the design worked. [`Law`](runtime.Law.html) turns that result into the object your firmware ticks. There are three kinds, and they differ in where the gains are:

| What you want | What to write | Where the gains are |
| --- | --- | --- |
| Gains that are fixed when you compile | `Law<kRes, float>` | In flash. A design that failed does not compile |
| Gains and limits to tune while it runs | `Law<kRes, float>::Tunable` | In RAM, changed with `set_gains` and `set_limits` |
| A design made on the target, such as from a value read at boot | `Law<kRes, float>::Dense` | In RAM, assigned from the design's result |

With fixed gains, the only RAM is the law's own memory, such as an integral, the last command, or an estimate, and a zero in a gain matrix costs nothing.

A limit is an option of the design, such as `ActuatorLimits{.lower = -10.0, .upper = 10.0}`. The command never leaves it, and the integral does not wind up against it. If something after the law cuts the command further, such as a driver's current limit, tell the law what the plant got with `back_calculate(u_sat)`.

To change a limit while the law runs, give a `::Tunable` or a `::Dense` law the same option: `law.set_limits(design::ActuatorLimits{.lower = -5.0f, .upper = 5.0f})`. Its other limits stay as they are. A limit that makes no sense, such as a lower end above the upper one, returns false and changes nothing. `actuator_limits()` reads the limit in force. It is a [`Bounds`](block.bounds.html): a lower and an upper end for each channel.

[Cascade control](topic.cascade-control.html) covers what goes around a law and runs with it as one `Law`, [Adaptive control](topic.adaptive-control.html) the laws whose gains move while they run, and [Stability margins](topic.stability-margins.html) how far a loop is from its limit.

Two pages are for writing C++ types yourself, which most programs never do. [`Holds`](block.holds.html) is for a function that returns a controller, and the [concepts](block.concepts-laws-and-estimators.html) are for code of yours that takes any controller: `SisoController` has `step(r, y)`, `SisoLaw` adds the limits, `track`, `last_command`, and `valid`, and `HoldsLimits` is a law whose limits change while it runs. The [Guide](guide.html) covers who owns a law, bumpless handover, and the order of a tick.
