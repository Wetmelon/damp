A law is designed by one call, `design::fn(plant, kTs, spec, options...)`, and deployed as `Law<kRes, T>`, which ticks with `step`. Its limits, integrators, delays, filter, and operating point are options of that call, and the law holds them: it clamps into its limits and its memory holds against the clamp.

Classical SISO laws (PID, PR, lead-lag, ADRC, Smith predictor, repetitive) run on one input and one reading, tuned by a rule (`SIMC`, `AMIGO`, `LoopShape`) or from gains you have. State feedback (MIMO) closes a loop on every state with an LQ or a placed gain, and adds tracking, a Kalman filter, and delays as options. MPC solves a QP each tick under limits on inputs, outputs, and states. Nonlinear has sliding mode, extremum seeking, and the safety filters that keep a command inside its constraints.

The [Guide](guide.html) covers what every law shares: limits and anti-windup, delays, who owns a law, and bumpless handover with `track`.
