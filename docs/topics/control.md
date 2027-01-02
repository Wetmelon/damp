A law is designed by one call, `design::fn(plant, kTs, spec, options...)`, and deployed as [`Law<kRes, T>`](runtime.Law.html), which ticks with `step`. Its limits, integrators, delays, filter, and operating point are options of that call, and the law holds them: it clamps into its limits and its memory holds against the clamp. [Laws and limits](topic.laws-and-limits.html) shows the three ways a law holds its design, and the limits every law shares.

Which law depends on the plant and on what you want from it:

| What you have | What to use | Topic |
| --- | --- | --- |
| One input and one reading, on a plant that a step test describes | A PID | [Single-loop control](topic.single-loop-control.html) |
| A sine to track, a loop to shape, a long dead time, or a periodic disturbance, on one input | A PR, a lead-lag, a Smith predictor, or a repetitive controller | [Single-loop control](topic.single-loop-control.html) |
| A plant known only by its order and its input's gain | ADRC | [Single-loop control](topic.single-loop-control.html) |
| Several states to feed back, inputs that move the same outputs, or an unstable plant such as a pendulum | An LQ law, with a Kalman filter where only some outputs are measured | [State feedback](topic.state-feedback.html) |
| Limits on outputs or states that the law must plan around | MPC, which solves a QP each tick | [MPC](topic.model-predictive-control.html) |
| A plant whose equations one linear model does not describe, such as a pendulum to swing up | Nonlinear MPC, which plans on the equations themselves each tick | [MPC](topic.model-predictive-control.html) |
| Two loops, one inside the other, or a law with a filter, a feedforward, or an actuator map | A cascade, or another stage around the law, as one `Law` | [Cascade control](topic.cascade-control.html) |
| A plant that a payload, a speed, or a temperature moves far from one model | A schedule of designs, or a design made again while the loop runs | [Adaptive control](topic.adaptive-control.html) |
| A loop to check, or to refuse where it is not robust | Its margins on the plant, and a `Require` on the design | [Stability margins](topic.stability-margins.html) |
| A plant you model poorly, under a bounded disturbance | Sliding mode | [Nonlinear control](topic.nonlinear-control.html) |
| A measured quantity to maximize or minimize | Extremum seeking | [Nonlinear control](topic.nonlinear-control.html) |
| A set that the command must stay inside | A safety filter around any law | [Nonlinear control](topic.nonlinear-control.html) |
| More actuators than motions to control, such as fourteen motors under a stage, or an arm on a rail | A law for the motions, and a `control_allocation` that shares the work | [Overactuated systems](topic.overactuated-systems.html) |

The [Guide](guide.html) covers what every law shares: limits and anti-windup, delays, who owns a law, and bumpless handover with `track`.
