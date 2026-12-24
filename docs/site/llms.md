# Damp

> Header-only C++20 control library for embedded systems. It designs controllers, estimators, and filters (LQR, LQI, LQG, MPC, PID, Kalman, IIR, FIR, and more) at compile time, and runs each as a small object, stack-only, on an MCU.

Version {version}. Boost Software License 1.0. Source: {github}

This file is for AI assistants that write code with Damp. Every page it links is plain Markdown. [llms-full.txt]({site}llms-full.txt) has the docs, the main design calls, and every option and spec in one file, about {tokens} tokens.

## Write Damp code like this

```cpp
#include "damp/control.hpp"
using namespace damp;

constexpr double kTs = 0.01; // [s]
constexpr StateSpace plant{.A = {{0.0, 1.0}, {-1.0, -0.5}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}}; // continuous

// State feedback with integral action and limits
static constexpr auto kLqi = design::state_feedback(plant, kTs, design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1},
    design::IntegralAction{.Q = 80.0}, design::ActuatorLimits{.lower = -1.2, .upper = 1.2});
static constinit Law<kLqi, float> lqi; // each tick: u = lqi.step(y_ref, x);

// PID from a first-order-plus-dead-time model and a tuning rule
static constexpr auto kPid = design::pid(design::FOPDT{.K = 2.0, .L = 0.05, .tau = 0.8}, kTs,
    design::SIMC{.tau_c = 0.1}, design::ActuatorLimits{.lower = 0.0, .upper = 12.0});
static constinit Law<kPid, float> pid; // each tick: u = pid.step(r, y);

// State feedback on a Kalman filter's estimate, holding the output at y_ref
static constexpr auto kLqg = design::state_feedback(plant, kTs, design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1},
    design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}, design::TrackedOutputs{});
static constinit Law<kLqg, float> lqg; // each tick: u = lqg.step(y_ref, y);

// A 50 Hz notch on a reading sampled at 1 kHz
constexpr double      kTsFilter = 1e-3; // [s]
static constexpr auto kNotch = design::notch({.center = 50.0, .Q = 5.0}, kTsFilter);
static constinit Law<kNotch, float> notch; // each sample: y = notch.step(x);
```

## Rules

- Damp needs GCC 13.3 or newer, or Clang 19 or newer, with `-std=c++20`. MSVC isn't supported.
- `damp/control.hpp` is the whole core firmware API. Motion profiles, path planning, and robot kinematics are outside it, in `damp/motion_pack.hpp`, with their types in `damp::trajectory` and `damp::kinematics` and their design calls in `damp::design`. Bode plots, simulation, and the `matlab::` aliases are in `damp/workbench.hpp`, which is for the host only.
- Every design call has one shape: `design::fn(plant, [Ts,] spec, options...)`. Options are types, such as `design::ActuatorLimits{...}`. They go last, in any order, with at most one of each kind. There is no options struct.
- Give a continuous plant and `Ts`. The design discretizes the plant, the cost, and the noise itself, so don't scale `Q` or `R` by `Ts`.
- To weigh an LQ design by tolerances (Bryson's rule), pass `design::BrysonWeights{.x_max = {...}, .u_max = {...}}` (or `.y_max`) as the spec in place of an `LQRCost`, and `IntegralAction{.integral_max = ...}` for the integrators. A tolerance of +Inf, or a list left out, weighs nothing. For `design::mpc`, pass the same type as `design::BrysonWeights{.y_max = {...}, .u_max = {...}, .du_max = {...}}` in place of an `MPCCost`. Its `.du_max` is a rate, in units of `u` per second, on a continuous plant, and a move per step on a discrete one.
- On a continuous plant, `KalmanNoise`'s `.Q` is a noise density and `.R` is the variance of one reading.
- A loop's delay is an option of the design, `design::InputDelay<N>{θ}` in seconds with θ ≤ N·Ts, never an argument of the tick. A loop ticked in a PWM interrupt, whose command takes effect at the next period, waits 1 Ts for its computation: `design::InputDelay{kTs}`. The hold adds half a period more, 1.5 Ts in all, and every design counts it itself, from the Ts it is given: never type 1.5 Ts, and never `InputDelay{0.5 * kTs}` for the hold.
- `design::SIMC{}` tunes at a closed-loop time constant of the loop's whole dead time, Skogestad's own choice, and a larger `.tau_c` is slower and more robust. Give a `.tau_c` where the model has no dead time of its own, as a `FirstOrderPlantEstimator`'s.
- A filter on the reading is part of the loop. Give `design::pid`, `lead`, `lag`, `lead_lag`, or `smith_predictor` the filter's design, `design::MeasurementFilter{kLpf}`, rather than adding its lag to the model by hand, and tick both: `u = pi.step(r, lpf.step(y))`.
- To fail the build when a loop loses robustness, give the design `design::Require{.phase_margin = 45, .gain_margin_db = 6, .Ms = 1.6}`: it is refused with `DesignStatus::margins_not_met` and carries `res.margins`. `design::loop_margins(plant, res)` gives the same margins for any law's result, on a step test's `FOPDT` too, its dead time exact. A design with no plant (gains, a spec alone) refuses a `Require`.
- Put limits in the design, with `ActuatorLimits` and `ActuatorRateLimits`. The law then clamps its command, and its memory holds against the clamp. `IntegralLimits` bounds the integral's share of the command, and `AntiWindup{.tracking_time}` unwinds it by back-calculation, on a PID, a PR, and an LQ law with an `IntegralAction` alike. Rate limits are per second, not per tick. If a later stage clamps the command, report it with `law.back_calculate(u_sat)`.
- To change a limit at run time, give `set_limits` the option that the design took: `pid.set_limits(design::ActuatorLimits{.upper = 0.8f})`. The other limits stay, and it returns false, with nothing changed, for ends that cross or are not finite. `pid.actuator_limits()` returns the option in force, and `actuator_rate_limits()`, `integral_limits()`, `disturbance_limits()`, and `state_limits()` the others. An MPC and an MHE have `output_limits()`, `state_limits()`, and `coupled_limits()` too: change an end on what the getter returns and set it back, as the list, the matrices, and the softness stay the design's.
- Check readings, references, and reported inputs with `damp::isfinite` before the tick: a law does not, and a NaN stays in its memory until `reset()`. A law with a filter does skip a bad reading by itself: it commands from the prediction, and `law.last_status() == UpdateStatus::refused` says so. Decide what repeated refusals do to the plant.
- A limit's end, or a field of an `OperatingPoint`, is a number for one input, state, or output, and a list for several: `ActuatorLimits{.lower = {-1.0, 0.0}, .upper = {1.0, 5.0}}`. A list of indices (`.outputs = {0}`) and `BrysonWeights`' fields are always in braces. In an `OperatingPoint`, write `.x = {}` for a field you skip before one you give.
- A plain LQR or MPC is a regulator: `step(x)`. It takes a `y_ref` only with `TrackedOutputs`, an `IntegralAction`, or a disturbance model.
- `step` returns a number when the law has one input, and a `ColVec` otherwise.
- An estimator on its own takes `update(y)` with each reading, gives `state()`, and takes `predict(u)` with the input applied until the next reading. A law with an estimator does both in its `step`. `reset()` returns an estimator, or a law and its estimator, to its start: the design's `InitialEstimate` option (absolute, as `state()` reports it), else 0 or the operating point, and a Kalman filter's covariance to an `InitialCovariance`, else its steady state; a filter built from a model takes the same two options in its constructor (left out, 0 and the identity) and returns to them, and the error-state Kalman filter's `reset()` clears its status and its NIS alone. `reset(x0)` starts it elsewhere, a `KalmanFilter`, an EKF, or a UKF from the P0 of its start, and `reset(x0, P0)` from another covariance. These and `set_state(x)` return a `[[nodiscard]] bool`, false with nothing changed for a value that is not finite or not a covariance: check it.
- An `ExtendedKalmanFilter` or an `UnscentedKalmanFilter` is built from its model, its `Ts`, and a process noise, then options in any order: `ExtendedKalmanFilter ekf{f, kTs, {.Q = Qc}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}};`. An `UnscentedKalmanFilter` also takes `design::SigmaPoints{.alpha = 1.0}`. Never pass an x0 or a P0 by position. `set_process_noise(Q)` changes the noise at run time, and `process_noise()` reads it.
- To reject an outlier, such as a GNSS or an encoder glitch, give the update an `InnovationGate` after the reading's covariance: `kf.update(y, C, R, {.max_nis = 11.34F})`, `ekf.update(h, y, R, {.max_nis = 11.34F})`, or `nav.update_position(p, R, {.max_nis = 11.34F})`. Where the design holds the covariance it goes after the reading, `kf.update(y, {.max_nis = 9.21F})`, and in the `step` of an EKF or a UKF it goes last, `ekf.step(h, y, R, u, {.max_nis = 11.34F})`. The threshold is a χ² quantile for the reading's size, not a number of standard deviations: 6.63, 9.21, and 11.34 reject 1 % of good readings of 1, 2, and 3 entries. A rejected reading changes nothing, `last_status()` is `UpdateStatus::rejected`, and `nis()` gives the NIS that failed. Don't write a gate by hand around `update`.
- When readings arrive at uneven times, call `predict(u, dt)` on an `ExtendedKalmanFilter` or an `UnscentedKalmanFilter` with the measured `dt`. It integrates the model and the noise density over that `dt`, so don't scale `Q`. A filter on a discrete model has no such form. `ErrorStateKalmanFilter` and `InsNavigator` always take the `dt` in `predict`, and `ESKFOrientationFilter` in `step`.
- When a reading arrives late, such as a GNSS fix or a camera's pose, don't apply it as if it were taken now. On an `ExtendedKalmanFilter` or an `UnscentedKalmanFilter`, use `LateReadings filter{ekf, Lookback<10>{}, h1, h2};`, which names the `h` of every sensor, and `filter.update(h2, y, R, age)`, with the time since the reading was taken in seconds. On an `InsNavigator`, use `DelayedInsNavigator nav{InsNavigator{kDesign.as<float>()}, Lookback<10>{}, 0.02F};`, which reaches 10 steps of 20 ms back, and `nav.update_position(p, age)`, the age in seconds too. It holds each reading until its filter reaches the epoch, so `last_status()` says whether the reading is held, and `readings_rejected()` counts those that failed their gate. A fixed delay on a linear plant is a `design::OutputDelay` of the design.
- When a reading wraps, such as a heading or a bearing, make its `h` a struct with a member `residual(y, y_hat)` that returns the wrapped difference, `return ColVec{wrap_pi(y[0] - y_hat[0])};`. The EKF and the UKF then form the innovation with it. Don't wrap the reading or the estimate yourself. `InsNavigator::update_heading` wraps already.
- Deploy a `constexpr` design as `Law<kRes, float>`, whose gains are constants. Use `Law<kRes, float>::Tunable` to change gains or limits at run time, and `::Dense` for a redesign of the same shape.
- To run an outer loop around an inner one, of any kind and size, design the outer law on the closed inner loop and join them: `static constexpr auto kInner = design::close_loop(motor, kCurrent, design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{10});`, `static constexpr auto kSpeed = design::pid(kInner, design::LoopShape{.crossover = 200.0});` with no `Ts`, and `static constexpr auto kDrive = design::cascade(kSpeed, kInner);`. Deploy it as `Law<kDrive, float>` and call `drive.step(r, m_outer, m_inner)` at the inner law's period, `m` what each law's own `step` takes after its reference. Don't chain the two laws by hand: the outer one winds up while the inner one is on its limit. To refuse an inner loop too slow for its outer one, `design::cascade(kSpeed, kInner, design::Separation{.min_ratio = 5})`, only with the `close_loop` model.
- To smooth the setpoint, put a filter ahead of the law: `static constexpr auto kLoop = design::prefilter(kPid, design::lowpass_1st({.cutoff = 2.0}, kTs));`, deployed as `Law<kLoop, float>` and ticked as the law is, `loop.step(r, y)`. The filter has the law's sample period and a gain of 1 at DC, and the law one reference.
- To filter the command, such as a notch at a resonance, put the filter after the law and the actuator's limits after the filter: `static constexpr auto kDrive = design::series(kPid, kNotch, design::ActuatorLimits{.lower = -12.0, .upper = 12.0});`, ticked as the law is. Leave the `ActuatorLimits` off the law itself, and give `design::pid` the same filter as `design::MeasurementFilter{kNotch}`, so that it is tuned with the filter's lag.
- To add a disturbance observer, a repetitive controller, or a PR to a law's command, use `static constexpr auto kDrive = design::augment(kPid, kDob, design::ActuatorLimits{.lower = -12.0, .upper = 12.0});`, ticked as `drive.step(r, y)`, or `drive.step(r, y, x)` on an LQ law that reads the state. Leave the `ActuatorLimits` off the parts, and don't add their outputs by hand: each part would take the others' excess at the clamp for its own. The terms are in the loop, so check it with `design::loop_margins(kPlant, kDrive)`, which takes every term but a repetitive controller.
- To feed the reference forward, use `static constexpr auto kDrive = design::feedforward(kPid, 1.0 / kPlantGain, design::ActuatorLimits{.lower = -12.0, .upper = 12.0});`, ticked as the law is. The second argument is the gain from r to u, a number, or a filter's design at the law's sample period. Leave the `ActuatorLimits` off the law itself. An LQ law with a reference has this gain in its design already.
- For an actuator with a dead zone or a gain that varies, such as a proportional valve, let the law ask for a flow or a force and invert the actuator after it: `static constexpr auto kValve = design::actuator_map(kPid, design::ActuatorCurve{.command = {0.0, 0.4, 1.0}, .output = {0.0, 8.0, 30.0}}, design::DeadZone{.lower = -0.2, .upper = 0.2}, design::ActuatorLimits{.lower = 0.0, .upper = 1.2});`. The tick returns the actuator's command, and the limits, `track`, and `back_calculate` are in the actuator's unit. The curve's commands are counted from the dead zone's edges. Put it last: `series`, `augment`, and `feedforward` go inside it.
- To schedule gains over one measured variable, such as a speed, build a table, `static constexpr auto kTable = design::schedule({0.0, 500.0, 1000.0}, [](double w) { return design::pid(plant_at(w), kTs, design::SIMC{}); });`, deploy it as `Law<kTable, float>`, and call `law.set_schedule(w)` before each tick: the gains are interpolated linearly between grid points and clamped to the grid. It takes `design::pid`, `design::state_feedback`, `design::kalman`, and `design::observer`; the sample period, the limits, and the integrated outputs must be the same at every point, and the operating point may move from point to point. It takes `design::mpc` too: the law then runs the design of the nearest grid point, and `design::SwitchHysteresis{.margin = ...}` after the design function keeps a noisy variable from switching it back and forth.
- A `constexpr` design that fails doesn't compile. For a design made at run time, check `res.success` before the first tick (`res.status` says why it failed), and build the runtime from the result, which deduces its type: `LQR law{res.as<float>()};`, `PIDController pid{res.as<float>()};`. Where the type cannot be deduced (a return type, a member), a runtime names what it holds beyond its gains with `damp::Holds`: `PIController<float, Holds::point>` for a design about an operating point, `Holds::handover` for a `Handover`'s fade, and the two together with `|`; `damp::runtime_t<decltype(res), float>` names the runtime of any design's result type, an LQ law's sizes are one `LqShape`, `LQR<LqShape{.nx = 2, .nu = 1}, float>`, a linear filter's one `ObserverShape`, `KalmanFilter<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>`, an MPC's one `MpcShape`, `MPC<MpcShape{.nx = 2, .nu = 1, .ny = 1, .np = 10, .nc = 4, .nz = 1}, float>`, and an MHE's one `MheShape`, `MHE<MheShape{.nx = 2, .nu = 1, .ny = 1, .nh = 8}, float>`. Keep `design::` calls out of interrupts.
- Units: a `frequency` is in Hz, as are filter cutoffs and centers. Loop bandwidths, natural frequencies, crossovers, and poles are in rad/s. A phase, such as a margin or a lead's boost, is in degrees, and an angle in radians. Times are in seconds. Each page gives the unit of every field.
- There is no heap, and nothing throws. Use `damp::` math on the target, not `std::`.
- The API changes between 0.x versions. Check a name on its page before using it, because code written for an older version may not compile. The [reference index]({site}reference-index.md) has every public name.

## Docs

{docs}

{topics}

## Optional

{optional}
