# Control

Laws that command a plant: classical single-loop control, state feedback on every state, model-predictive control, and nonlinear control.

A law is designed by one call, `design::fn(plant, kTs, spec, options...)`, and deployed as `Law<kRes, T>`, which ticks with `step`. Its limits, integrators, delays, filter, and operating point are options of that call, and the law holds them: it clamps into its limits and its memory holds against the clamp. Laws and limits shows the three ways a law holds its design, and the limits every law shares.

Which law depends on the plant. One input and one reading, on a plant a step test describes, take a PID, in Classical SISO. The same topic has a PR for a sine at a known frequency, lead-lag to shape a loop you have a model of, ADRC for a plant you know only by its order and its input's gain, a Smith predictor for a dead time longer than the plant's lag, and a repetitive controller for a periodic disturbance. Several states to feed back, inputs that move the same outputs, or an unstable plant such as a pendulum take an LQ law, in State feedback (MIMO), with a Kalman filter where only some outputs are measured. Limits on outputs or states that the law must plan around, not only clamp, take MPC, which solves a QP each tick. A plant you model poorly under a bounded disturbance, a quantity to maximize, or a set the command must stay inside take a law of Nonlinear: sliding mode, extremum seeking, or a safety filter.

The Guide covers what every law shares: limits and anti-windup, delays, who owns a law, and bumpless handover with `track`.

- Laws and limits: How every design deploys, as a Law whose gains and limits are constants of its type, members you retune, or the runtime of a design made at start-up, the Bounds every limit is, and the shapes every law and estimator follows. (1 runtime, 3 pages of blocks)

- Classical SISO: PID and PR controllers, lead-lag compensators, ADRC, Smith predictors, repetitive control, and cascades of them. (10 functions, 8 runtimes)

- State feedback (MIMO): LQ controllers on every state, with tracking, integrators, filters, delays, and limits, model inverses for feedforward, and inner loops closed for a cascade. (5 functions, 3 runtimes, 1 page of blocks)

- MPC: Model-predictive control and the QP solvers it runs on, continuous and mixed-integer. (7 functions, 5 runtimes, 2 pages of blocks)

- Nonlinear: Sliding mode, extremum-seeking control, and the safety filters that project a command onto its constraints. (4 functions, 4 runtimes, 1 page of blocks)

## Laws and limits

How every design deploys, as a Law whose gains and limits are constants of its type, members you retune, or the runtime of a design made at start-up, the Bounds every limit is, and the shapes every law and estimator follows.

Its example and every page of Laws and limits are on its topic page.

## Classical SISO

PID and PR controllers, lead-lag compensators, ADRC, Smith predictors, repetitive control, and cascades of them.

Its example and every page of Classical SISO are on its topic page.

## State feedback (MIMO)

LQ controllers on every state, with tracking, integrators, filters, delays, and limits, model inverses for feedforward, and inner loops closed for a cascade.

Its example and every page of State feedback (MIMO) are on its topic page.

## MPC

Model-predictive control and the QP solvers it runs on, continuous and mixed-integer.

Its example and every page of MPC are on its topic page.

## Nonlinear

Sliding mode, extremum-seeking control, and the safety filters that project a command onto its constraints.

Its example and every page of Nonlinear are on its topic page.
