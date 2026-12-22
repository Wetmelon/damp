A law is designed by one call, `design::fn(plant, kTs, spec, options...)`, and deployed as [`Law<kRes, T>`](runtime.Law.html), which ticks with `step`. Its limits, integrators, delays, filter, and operating point are options of that call, and the law holds them: it clamps into its limits and its memory holds against the clamp. [Laws and limits](topic.laws-and-limits.html) shows the three ways a law holds its design, and the limits every law shares.

Which law depends on the plant and on what you want from it:

| What you have | What to use | Topic |
| --- | --- | --- |
| One input and one reading, on a plant that a step test describes | A PID | [Classical SISO](topic.classical-siso.html) |
| A sine to track, a loop to shape, a long dead time, or a periodic disturbance, on one input | A PR, a lead-lag, a Smith predictor, or a repetitive controller | [Classical SISO](topic.classical-siso.html) |
| A plant known only by its order and its input's gain | ADRC | [Classical SISO](topic.classical-siso.html) |
| Several states to feed back, inputs that move the same outputs, or an unstable plant such as a pendulum | An LQ law, with a Kalman filter where only some outputs are measured | [State feedback (MIMO)](topic.state-feedback-mimo.html) |
| Limits on outputs or states that the law must plan around | MPC, which solves a QP each tick | [MPC](topic.mpc.html) |
| A plant you model poorly, under a bounded disturbance | Sliding mode | [Nonlinear](topic.nonlinear.html) |
| A measured quantity to maximize or minimize | Extremum seeking | [Nonlinear](topic.nonlinear.html) |
| A set that the command must stay inside | A safety filter around any law | [Nonlinear](topic.nonlinear.html) |

The [Guide](guide.html) covers what every law shares: limits and anti-windup, delays, who owns a law, and bumpless handover with `track`.
