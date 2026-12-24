# Simulation

Simulates a law closed around its plant, on the host. Simulates a piecewise-LTI plant driven by events, with an exact ZOH between them. Simulates a closed loop whose laws tick at different rates. Sets what a sampled simulation records, and makes its ticks fire late.

Header <damp/simulation/simulate.hpp>, Header <damp/simulation/hybrid.hpp>, Header <damp/simulation/multirate.hpp>, Header <damp/simulation/sampled_options.hpp>, Category Analysis and simulation

## Overview

Run the law you flash on a model of its plant before it meets the hardware: the software-in-the-loop (SIL) check. The solver integrates the continuous plant in fine steps, and the law ticks at its own period, its command held between ticks as on the target. Host only: `#include <damp/workbench.hpp>`. The results are `std::vector`s, so none of this goes in firmware. Which call for which job:

- a law that ticks every Ts on a continuous plant, the usual SIL: `sim::simulate_sampled(plant, output, tick, solver, kTs, x0, {t0, tf}, opts...)`, the plant a `Dynamics` f(x, u) or a time-varying f(t, x, u);

- a SISO law, `step(r, y)`, on a continuous `StateSpace` with a constant reference: `sim::simulate_lti_siso(sys, law, r, solver, kTs, x0, {t0, tf}, opts...)`;

- laws at several rates, an inner loop every tick and an outer one every tenth: `sim::simulate_two_rate` or `sim::simulate_multirate`;

- a switched plant, linear in each mode and driven by events such as PWM edges: `sim::simulate_piecewise_lti`;

- a continuous law that acts at every solver step: `sim::simulate`, `sim::simulate_lti`, or `sim::simulate_state_feedback`;

- a plant that is discrete as written: `sim::simulate_discrete` or `sim::simulate_discrete_nonlinear`.

#### Example

```cpp
// A heater, in °C above ambient: dθ/dt = (2·u − θ) / 30, u in [0, 1]
constexpr StateSpace heater{.A = Matrix{{-1.0 / 30.0}}, .B = Matrix{{2.0 / 30.0}}, .C = Matrix{{1.0}}};
constexpr double     kTs = 0.1; // [s]
constexpr auto       kPi = design::pid(design::Parallel{.Kp = 4.0, .Ki = 0.5}, kTs, design::ActuatorLimits{.lower = {0.0}, .upper = {1.0}});
Law<kPi, float>      law; // the firmware's law, in float

// 1.5 °C asked for 60 s: RK4 at ten steps a tick, each tick up to 2 ms late
const sim::FixedStepSolver solver(sim::RK4<1>{}, kTs / 10.0);
const auto run = sim::simulate_lti_siso(heater, law, 1.5, solver, kTs, ColVec{0.0}, {0.0, 60.0}, design::TickJitter{.peak = 0.002});
// run.t, run.y, and run.u at every solver step, run.command at every tick, and run.success

// A nonlinear plant is a Dynamics f(x, u): a pendulum held up by a law that acts at every step
const auto pendulum = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x[1], (9.81 * damp::sin(x[0])) + u[0]}; };
const auto read = [](const ColVec<2>& x) { return x; }; // angle and rate, measured
const auto hold_up = [](const ColVec<2>& y) { return ColVec{(-30.0 * y[0]) - (8.0 * y[1])}; };
const auto fall = sim::simulate(pendulum, read, hold_up, sim::FixedStepSolver(sim::RK4<2>{}, 0.001), ColVec{0.2, 0.0}, {0.0, 3.0});
```

Each call returns a `SimulationResult`: the times, the states, the outputs, and the input the plant received at every recorded step, and, for a sampled run, what each tick read and returned. Its `success` is false when the run stopped short of tf: a period of 0 or less, an empty span, an option out of its range, or a solver that failed. The sizes come from the arguments: NX from x0, NY from what the output map returns, and NU from what the law returns.

#### Sampled runs

`simulate_sampled`, `simulate_lti_siso`, `simulate_multirate`, `simulate_two_rate`, and `simulate_two_rate_lti` take options after the time span, in any order, at most one of each kind:

- `design::InputDelay`: the time from a tick's reading to its command reaching the plant;

- `design::TickJitter`: ticks that fire late, by a seeded random time up to a peak;

- `design::LogStride`: how many integration steps one recorded sample stands for;

- `design::OperatingPoint`: its `.u` is the input the plant holds until the first command arrives.

A law in another precision than the plant, a deployed float law on a double plant, ticks in its own: a tick that takes a `ColVec<NY, float>` is handed the reading in float, and the command it returns, a number or a `ColVec` of either precision, reaches the plant in the plant's.

#### The sample time

- A continuous plant: `simulate_lti` and `simulate_lti_siso` take a model with `sys.Ts` 0. The law's period is the `Ts` argument, and the solver's step, the plant's substep, is at most `Ts`.

- A discrete plant: `simulate_discrete` takes one step of the model per call, and its `sys.Ts` only labels the times. Give it a model sampled at the period the law runs at.

- Several rates: `Ts` is the fastest law's period, and the solver's step is at most `Ts`.

A switched plant, such as a converter whose switch changes its equations at each PWM edge, is linear in each mode: give each mode as a continuous `StateSpace` (`Ts` 0) in a `PiecewiseLTI`, and `simulate_piecewise_lti` advances it exactly, with the matrix exponential (`Exact`), from one event to the next, the input held over each interval. Two callbacks drive it: the schedule returns the absolute time of the next event, and the event handler returns the mode, the input, and the state from there on. A nonlinear plant (a drone, a flexible mechanism) stays on `simulate` or `simulate_sampled`: don't force it into linear modes.

#### Example

```cpp
// A buck converter, x = [i_L, v_C] and u = V_in: the switch on (mode 0), then off (mode 1)
constexpr double     L = 10e-6, C = 100e-6, R = 2.0;
constexpr StateSpace on{.A = Matrix{{0.0, -1.0 / L}, {1.0 / C, -1.0 / (R * C)}}, .B = Matrix{{1.0 / L}, {0.0}}, .C = Matrix{{0.0, 1.0}}};
constexpr StateSpace off{.A = on.A, .B = Matrix{{0.0}, {0.0}}, .C = on.C};
const sim::PiecewiseLTI<2, 2, 1, 1> buck{.modes = {on, off}};

constexpr double kPwm = 10e-6, kDuty = 0.4; // 100 kHz, 40 % on
const auto next_edge = [](double t, std::size_t mode, const auto& x, const auto& u) {
    return t + ((mode == 0 ? kDuty : 1.0 - kDuty) * kPwm); // the absolute time of the next edge
};
const auto toggle = [](double t, std::size_t mode, const auto& x, const auto& y, const auto& u) {
    return sim::HybridEventAction<2, 1>{.mode = 1 - mode, .u = u, .x = x};
};
const auto run = sim::simulate_piecewise_lti(buck, 0, ColVec{0.0, 0.0}, ColVec{12.0}, {0.0, 0.01}, next_edge, toggle);
// run.y[k][0] is v_C, settling near 0.4 · 12 V; run.mode[k] is the switch at each sample
```

By default a run records a sample at each event. A config with `.log = LogPolicy::FixedStride` and an `.h_fine` also records every `h_fine` inside the intervals, for a ripple's waveform: `EventSimConfig{.log = LogPolicy::FixedStride, .h_fine = 1e-7}`. Write a long run of it with `write_npy` rather than plotting it in HTML.

Firmware runs its loops at several rates: a current loop in an interrupt at kilohertz, a speed or a position loop in a task at a tenth or a hundredth of that. A SIL that runs them all at one rate misses what the rates do to each other: the outer loop's reference held between its ticks, and the plant the outer loop sees only on its own grid. Those are where most "works in the simulation, oscillates on the bench" gaps come from. `simulate_two_rate` runs an outer law that gives the inner one its reference, and `simulate_multirate` runs one step per base tick that schedules its own laws with `fires_at`.

#### Example

```cpp
// A DC motor, x = [i, ω] and u = V: a current loop every 100 µs under a speed loop every 1 ms
constexpr double R = 1.0, L = 1e-3, Kt = 0.05, J = 1e-4;
const auto motor = [](const ColVec<2>& x, const ColVec<1>& u) {
    return ColVec{(u[0] - (R * x[0]) - (Kt * x[1])) / L, (Kt * x[0]) / J};
};
const auto read = [](const ColVec<2>& x) { return x; }; // the current and the speed, measured
constexpr double kTs = 1e-4; // [s] the current loop's period, the base tick
PIController<double> speed_pi{design::pid(design::Parallel{.Kp = 0.2, .Ki = 4.0}, 10 * kTs)};
PIController<double> current_pi{design::pid(design::Parallel{.Kp = 1.0, .Ki = 1000.0}, kTs)};
const auto speed = [&](double t, const ColVec<2>& y) { return speed_pi.step(100.0, y[1]); }; // → i* [A]
const auto current = [&](double t, const ColVec<1>& i_ref, const ColVec<2>& y) { return current_pi.step(i_ref[0], y[0]); }; // → V

// The speed loop every 10 base ticks, the current loop every tick
const auto run = sim::simulate_two_rate(motor, read, speed, 10, current, 1, sim::FixedStepSolver(sim::RK4<2>{}, kTs / 10.0), kTs, ColVec{0.0, 0.0}, {0.0, 0.5});
// run.y holds the current and the speed; run.r, the current the speed loop asked for, held between its ticks
```

#### The model

- `Ts_base` is the period of the fastest law, the base tick.

- Each law fires every `divisor` base ticks, an integer of 1 or more.

- The plant is continuous: the solver advances it between base ticks with the input held, the command of the law that drives it.

- Every crossing between rates is a sample and hold: from a slower law to a faster one, and from the laws to the plant.

- The options are `simulate_sampled`'s, after the time span: `design::InputDelay` on the plant's input, `design::TickJitter` on the base ticks, `design::LogStride`, and `design::OperatingPoint`.

#### Each base tick

At base tick k, at the time $t = t_0 + k\,T_{s,base}$, in this order:

- the plant's output is sampled, y = output(x);

- the laws that fire on this tick run, the slowest first: in a cascade, the outer law updates the held reference, then the inner law updates the held input;

- the plant is integrated over the base period with the input held.

With every divisor 1, a run is a single-rate one, the same as `simulate_sampled`'s with the same law.

`simulate_sampled`, `simulate_lti_siso`, `simulate_multirate`, and the two-rate simulations take these options after the time span, in any order, at most one of each kind, beside `design::InputDelay`, the time from a tick's reading to its command reaching the plant, and `design::OperatingPoint`, whose `.u` the plant holds until the first command arrives.

## Functions

- `sim::simulate(plant, output, controller, solver, x0, t_span);`: Simulates a nonlinear plant under a continuous law that acts at every solver step.

```cpp
template<size_t NX, typename T, typename Plant, typename Output, typename Controller, typename Solver, size_t NY = /* computed */, size_t NU = /* computed */>
SimulationResult<NX, NU, NY, T> simulate(Plant&& plant,
                                         Output&& output,
                                         Controller&& controller,
                                         const Solver& solver,
                                         const ColVec<NX, T>& x0,
                                         const damp::pair<T, T>& t_span);
```

The plant dynamics are dx/dt = plant(x, u) (a Dynamics, `model_concepts`.hpp) or plant(t, x, u), the output is y = output(x), and the controller computes u = controller(y). At each solver step, the controller output is computed from the current output, then held constant for the duration of the integration step (zero-order hold).

| Argument | Meaning |
| --- | --- |
| `plant` | Plant dynamics: dx/dt = plant(x, u) or plant(t, x, u). |
| `output` | Output function: y = output(x). |
| `controller` | Controller: u = controller(y). |
| `solver` | ODE solver instance. |
| `x0` | Initial state. |
| `t_span` | Simulation time span {t0, tf}. |

Returns: `SimulationResult` with time, state, output, and input history.

- `sim::simulate_sampled(plant, output, controller, fine_solver, Ts, x0, t_span, opts...);`: Simulates a continuous plant under a law that ticks every Ts, its command held between ticks.

```cpp
template<size_t NX, typename T, typename Plant, typename Output, typename Controller, typename Solver, size_t NY = /* computed */, size_t NU = /* computed */, typename... Opts>
SimulationResult<NX, NU, NY, T> simulate_sampled(
    Plant&& plant,
    Output&& output,
    Controller&& controller,
    const Solver& fine_solver,
    T Ts,
    const ColVec<NX, T>& x0,
    const damp::pair<T, T>& t_span,
    const Opts&... opts);
```

The closed loop runs at two rates: the controller is evaluated once per control period `Ts` and its output held (zero-order hold) while `fine_solver` integrates the continuous plant across that period, recording every sub-step. So the trajectory keeps full resolution between control updates (smooth, accurate continuous response) even though the controller only ticks at `Ts`. This is the digital-control pattern — a current loop or servo updating at `Ts` while the physical plant evolves continuously — and it decouples the integration rate from the control rate, unlike `simulate` where the controller fires on every solver step.

Without options a command takes effect the instant its tick reads y. A real one takes the tick's run time, or the wait for the PWM's next period: `design::InputDelay{theta}` holds it back θ seconds, any fraction of a period or several periods, up to N·Ts as in a design. The plant's input is 0 until the first command arrives, or the `.u` of a `design::OperatingPoint{.x = {}, .u = {u_op}}` given with the options: a SIL that starts at the point its law's design took passes that point, and the plant stays at rest through the delay. The result keeps both signals: `command`, what the law returned at each tick, and `u`, the input the plant received. The delay is the true plant's, so it may differ from the one the law's design models, or be given to the simulation alone. `design::TickJitter{.peak = 2e-6}` fires each tick late, and `design::LogStride{10}` records every tenth sub-step.

A law in float on a double plant needs no casts: the tick takes the reading as a `ColVec<NY, float>` and returns the law's command as it is. A tick with a Recorder as its last parameter records its internal signals by name.

| Argument | Meaning |
| --- | --- |
| `plant` | Continuous plant dx/dt = f(x, u) (a Dynamics) or f(t, x, u). |
| `output` | Measurement map y = g(x). |
| `controller` | Sampled law u = c(t, y), held for each control period. |
| `fine_solver` | Fixed-step continuous solver (sub-step within Ts). |
| `Ts` | Control period [s]. |
| `x0` | Initial plant state. |
| `t_span` | Integration interval {t0, tf}. |
| `opts` | `design::InputDelay`, `design::TickJitter`, `design::LogStride`, and `design::OperatingPoint`, in any order, at most one of each kind. |

- `sim::simulate_lti(sys, controller, solver, x0, t_span);`: Simulates a continuous LTI plant under a law that acts at every solver step.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Controller, typename Solver>
SimulationResult<NX, NU, NY, T> simulate_lti(const StateSpace<NX, NU, NY, T, NW, NV>& sys,
                                             Controller&& controller,
                                             const Solver& solver,
                                             const ColVec<NX, T>& x0,
                                             const damp::pair<T, T>& t_span);
```

Uses `StateSpace` matrices (A, B, C, D) as the plant. Plant output is y = Cx + Du with the ZOH control that was applied over the step just completed; the controller then updates u for the next interval (one fixed-point update closes direct feedthrough when D ≠ 0).

| Argument | Meaning |
| --- | --- |
| `sys` | Continuous-time state-space system (Ts == 0). |
| `controller` | u = controller(y). |
| `solver` | ODE solver. |
| `x0` | Initial state. |
| `t_span` | {t0, tf}. |

- `sim::simulate_state_feedback(plant, output, controller, solver, x0, t_span);`: Simulates a nonlinear plant under a continuous law that reads the whole state.

```cpp
template<size_t NX, typename T, typename Plant, typename Output, typename Controller, typename Solver, size_t NY = /* computed */, size_t NU = /* computed */>
SimulationResult<NX, NU, NY, T> simulate_state_feedback(
    Plant&& plant,
    Output&& output,
    Controller&& controller,
    const Solver& solver,
    const ColVec<NX, T>& x0,
    const damp::pair<T, T>& t_span);
```

As `simulate`, but the law is handed the state x in place of the output y. The output is computed for the record only.

| Argument | Meaning |
| --- | --- |
| `plant` | dx/dt = plant(x, u) (a Dynamics) or plant(t, x, u). |
| `output` | y = output(x) — for recording only. |
| `controller` | u = controller(x) — state feedback. |
| `solver` | ODE solver instance. |
| `x0` | Initial state. |
| `t_span` | {t0, tf}. |

- `sim::simulate_discrete(sys, controller, x0, n_steps);`: Simulates a discrete LTI plant under a law that acts once per step.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Controller>
SimulationResult<NX, NU, NY, T> simulate_discrete(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    Controller&& controller,
    const ColVec<NX, T>& x0,
    size_t n_steps);
```

Steps x[k+1] = A x[k] + B u[k], with u[k] = controller(y[k]) and the output y[k] = C x[k] + D u[k]. When D ≠ 0 the controller is evaluated once with the previous u held (zero at k = 0), then y is recomputed with the new u, so the recorded outputs include the direct feedthrough.

| Argument | Meaning |
| --- | --- |
| `sys` | Discrete-time state-space system (Ts > 0). |
| `controller` | u = controller(y). |
| `x0` | Initial state. |
| `n_steps` | Number of time steps to simulate. |

- `sim::simulate_lti_siso(sys, controller, r, fine_solver, Ts, x0, t_span, opts...);`: Simulates a continuous SISO LTI plant under a SISO law that ticks every Ts, with a constant reference.

```cpp
template<size_t NX, size_t NW, size_t NV, typename T, typename Controller, typename Solver, typename... Opts>
SimulationResult<NX, 1, 1, T> simulate_lti_siso(const StateSpace<NX, 1, 1, T, NW, NV>& sys,
                                                Controller& controller,
                                                T r,
                                                const Solver& fine_solver,
                                                T Ts,
                                                const ColVec<NX, T>& x0,
                                                const damp::pair<T, T>& t_span,
                                                const Opts&... opts);
```

The law ticks every `Ts` with `step(r, y)`, its command held between ticks, and `fine_solver` integrates the plant between them: the same law object that runs on the target, checked on the host.

The sampled measurement is y = Cx + D·u with the input held from the previous period (zero before the first tick); recorded samples inside a period use that period's u.

A law in another precision than the plant, a `Law<kRes, float>` on a double plant, is stepped in its own: r and each reading are cast to it, and its command to the plant's.

| Argument | Meaning |
| --- | --- |
| `sys` | Continuous plant (SISO: NU = NY = 1). |
| `controller` | Object with `step(T r, T y) -> T` (e.g. `PIDController` after discretize). |
| `r` | Constant reference. |
| `fine_solver` | Fixed-step solver for plant substeps. |
| `Ts` | Controller sample period [s] (ZOH interval). |
| `x0` | Initial state. |
| `t_span` | {t0, tf}. |
| `opts` | `simulate_sampled`'s options: `design::InputDelay`, `design::TickJitter`, `design::LogStride`, and `design::OperatingPoint`. |

- `sim::simulate_discrete_nonlinear(plant, output, controller, x0, Ts, n_steps);`: Simulates a nonlinear plant that is discrete as written, x[k+1] = f(k, x[k], u[k]), under a law.

```cpp
template<size_t NX, typename T, typename Plant, typename Output, typename Controller, size_t NY = /* computed */, size_t NU = /* computed */>
SimulationResult<NX, NU, NY, T> simulate_discrete_nonlinear(
    Plant&& plant,
    Output&& output,
    Controller&& controller,
    const ColVec<NX, T>& x0,
    T Ts,
    size_t n_steps);
```

Steps a user-supplied discrete map x[k+1] = f(k, x[k], u[k]) directly — no ODE solver, no continuous-time integration. This is the path for plants that are natively discrete and nonlinear (a switching-model converter, a sampled-data map, a difference equation identified from data), where the continuous `simulate()` overloads don't apply.

Timing matches `simulate_discrete()`: at each step the output is computed from the current state, the controller produces u from that output, then the plant map advances the state (zero-order hold on u across the step).

| Argument | Meaning |
| --- | --- |
| `plant` | Discrete dynamics: x[k+1] = plant(k, x, u). |
| `output` | Output map: y = output(x). |
| `controller` | Controller: u = controller(y). |
| `x0` | Initial state. |
| `Ts` | Sample time [s] — used only to populate the time vector. |
| `n_steps` | Number of steps to simulate. |

Returns: `SimulationResult` with time, state, output, and input history (`n_steps` + 1 samples).

- `sim::simulate_piecewise_lti(plant, mode0, x0, u0, t_span, schedule, on_event, config);`: Simulates a piecewise-LTI plant, advanced exactly from one event to the next, the input held between them.

```cpp
template<size_t NModes, size_t NX, size_t NU, size_t NY, typename T, typename Schedule, typename OnEvent>
HybridSimulationResult<NX, NU, NY, T> simulate_piecewise_lti(
    const PiecewiseLTI<NModes, NX, NU, NY, T>& plant,
    std::size_t mode0,
    const ColVec<NX, T>& x0,
    const ColVec<NU, T>& u0,
    const damp::pair<T, T>& t_span,
    Schedule&& schedule,
    OnEvent&& on_event,
    EventSimConfig<T> config = {});
```

| Argument | Meaning |
| --- | --- |
| `plant` | Mode table (continuous `StateSpace`, Ts == 0). |
| `mode0` | Initial mode index in [0, NModes). |
| `x0` | Initial state. |
| `u0` | Initial input (held until first OnEvent change). |
| `t_span` | {t0, tf}. |
| `schedule` | Next event time. |
| `on_event` | Mode/input/state update at events. |
| `config` | Logging and limits. |

- `sim::exact_lti_step(sys, x, u, h);`: Exact open-loop step of a single continuous LTI system.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
ColVec<NX, T> exact_lti_step(const StateSpace<NX, NU, NY, T, NW, NV>& sys,
                             const ColVec<NX, T>& x,
                             const ColVec<NU, T>& u,
                             T h);
```

Host helper for piecewise-Exact SILs (also used by unit tests).

- `sim::locate_zero_crossing_exact(sys, x0, u, t0, t1, g, tol, max_iter);`: Locate a state zero-crossing of g(x) on an Exact LTI segment.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename G>
T locate_zero_crossing_exact(const StateSpace<NX, NU, NY, T, NW, NV>& sys,
                             const ColVec<NX, T>& x0,
                             const ColVec<NU, T>& u,
                             T t0,
                             T t1,
                             G&& g,
                             T tol = T{0},
                             int max_iter = 200);
```

Advances from `x0` under constant `u` with the given continuous LTI system. Assumes g(x0) and g(x(t1)) have opposite signs (or a root in between). Returns the time in (t0, t1] where g crosses zero (bisection on Exact evaluations), or `t1` if there is no sign change.

| Argument | Meaning |
| --- | --- |
| `sys` | Continuous LTI system advanced exactly over the segment. |
| `x0` | State at `t0`. |
| `u` | Input held constant over the segment. |
| `t0` | [s] Segment start. |
| `t1` | [s] Segment end. |
| `g` | Guard function g(x); the crossing is where it changes sign. |
| `tol` | [s] Bracket width to stop at; 0 (default) → 4·eps·max(\|t0\|, \|t1\|), i.e. resolved to a few ULPs of the segment's own time scale. |
| `max_iter` | Bisection cap. |

- `sim::fires_at(tick, divisor);`: Returns whether a law that fires every `divisor` base ticks fires on base tick `tick`.

```cpp
constexpr bool fires_at(std::size_t tick, std::size_t divisor);
```

Tick 0 fires for every divisor of 1 or more, so the held signals start on the first sample. A divisor of 0 never fires.

- `sim::simulate_multirate(plant, output, control_step, fine_solver, Ts_base, x0, t_span, opts...);`: Simulates a continuous plant under one control step per base tick, which runs the laws that fire on it.

```cpp
template<size_t NX, typename T, typename Plant, typename Output, typename ControlStep, typename Solver, size_t NY = /* computed */, size_t NU = /* computed */, typename... Opts>
SimulationResult<NX, NU, NY, T> simulate_multirate(
    Plant&& plant,
    Output&& output,
    ControlStep&& control_step,
    const Solver& fine_solver,
    T Ts_base,
    const ColVec<NX, T>& x0,
    const damp::pair<T, T>& t_span,
    const Opts&... opts);
```

At each base tick k, `u = control_step(k, t, y)` runs once, and u is held while `fine_solver` integrates the plant over the next `Ts_base`. The control step schedules its laws itself, with `fires_at(k, divisor)` or any logic of its own.

| Argument | Meaning |
| --- | --- |
| `plant` | Continuous plant dx/dt = f(x, u) (a Dynamics) or f(t, x, u). |
| `output` | Measurement map y = g(x). |
| `control_step` | The laws that fire at base tick k. |
| `fine_solver` | Fixed-step continuous solver. |
| `Ts_base` | Base (fastest) discrete period [s]. |
| `x0` | Initial plant state. |
| `t_span` | Integration interval {t0, tf}. |
| `opts` | `simulate_sampled`'s options: `design::InputDelay`, `design::TickJitter`, `design::LogStride`, and `design::OperatingPoint`. |

#### See also

- `simulate_sampled`, the same run when `control_step` runs every law on every tick

- `sim::simulate_two_rate(plant, output, outer, outer_div, inner, inner_div, fine_solver, Ts_base, x0, t_span, opts...);`: Simulates a cascade of two laws at two rates on a continuous plant: an outer law that gives the inner one its reference.

```cpp
template<size_t NX, typename T, typename Plant, typename Output, typename Outer, typename Inner, typename Solver, size_t NY = /* computed */, size_t NR = /* computed */, size_t NU = /* computed */, typename... Opts>
TwoRateSimulationResult<NX, NU, NY, NR, T> simulate_two_rate(
    Plant&& plant,
    Output&& output,
    Outer&& outer,
    std::size_t outer_div,
    Inner&& inner,
    std::size_t inner_div,
    const Solver& fine_solver,
    T Ts_base,
    const ColVec<NX, T>& x0,
    const damp::pair<T, T>& t_span,
    const Opts&... opts);
```

The outer law fires every `outer_div` base ticks and gives the reference r, held for the inner law. The inner law fires every `inner_div` base ticks and gives the plant's input u, held. Both read the plant's sample at the start of the base tick, as two tasks that share one ADC sample on the target.

In a typical cascade `inner_div` is 1 (an interrupt) and `outer_div` is much larger (a task). The outer law sees the plant only on its own grid: what happens between its ticks reaches it a tick late.

| Argument | Meaning |
| --- | --- |
| `plant` | Continuous plant dx/dt = f(x, u) (a Dynamics) or f(t, x, u). |
| `output` | Measurement map y = g(x). |
| `outer` | Outer reference law (fires every `outer_div` base ticks). |
| `outer_div` | Outer period as multiple of Ts_base. |
| `inner` | Inner plant-input law (fires every `inner_div` base ticks). |
| `inner_div` | Inner period as multiple of Ts_base. |
| `fine_solver` | Fixed-step continuous solver. |
| `Ts_base` | Base (fastest) discrete period [s]. |
| `x0` | Initial plant state. |
| `t_span` | Integration interval {t0, tf}. |
| `opts` | `simulate_sampled`'s options: `design::InputDelay` (on u), `design::TickJitter` (on the base ticks), `design::LogStride`, and `design::OperatingPoint` (the u held before the first command). |

- `sim::simulate_two_rate_lti(sys, outer, outer_div, inner, inner_div, fine_solver, Ts_base, x0, t_span, opts...);`: Simulates a cascade of two laws at two rates on a continuous LTI plant.

```cpp
template<size_t NX, size_t NU, size_t NY, size_t NW, size_t NV, typename T, typename Outer, typename Inner, typename Solver, size_t NR = /* computed */, typename... Opts>
TwoRateSimulationResult<NX, NU, NY, NR, T> simulate_two_rate_lti(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    Outer&& outer,
    std::size_t outer_div,
    Inner&& inner,
    std::size_t inner_div,
    const Solver& fine_solver,
    T Ts_base,
    const ColVec<NX, T>& x0,
    const damp::pair<T, T>& t_span,
    const Opts&... opts);
```

The plant is ẋ = A x + B u. The laws read y = C x + D u with the input held from the previous base tick (zero before the first), as `simulate_lti_siso` does, and each recorded sample uses the input held over its period, so every recorded pair of y and u satisfies y = C x + D u. The other arguments and the options are `simulate_two_rate`'s.

## SimulationResult

Holds a closed-loop simulation's run: its times, states, outputs, and inputs, and what each tick read and returned.

| Field | Type | Meaning |
| --- | --- | --- |
| `t` | `std::vector<T>` | Time points. |
| `x` | `std::vector<ColVec<NX, T>>` | State history. |
| `y` | `std::vector<ColVec<NY, T>>` | Output history. |
| `u` | `std::vector<ColVec<NU, T>>` | Control input history: the input the plant received, after any `InputDelay`. |
| `success` | `bool` | false when the run stopped before tf: a failed solve (nfev cap, min step, an implicit stage that did not converge) or invalid input (a period ≤ 0, an empty span, an option out of its range). |
| `t_tick` | `std::vector<T>` | [s] When each tick read the plant. |
| `reading` | `std::vector<ColVec<NY, T>>` | What it read: y there, a `sim::noisy` map's noise included. |
| `command` | `std::vector<ColVec<NU, T>>` | What it returned, which reaches the plant an `InputDelay` later. |
| `signals` | `std::vector<Signal>` | What it recorded (Recorder). |

## EventSimConfig

Sets what a piecewise-LTI run records and how many events it takes at most.

| Field | Type | Meaning |
| --- | --- | --- |
| `log` | `LogPolicy` | Sampling density. |
| `h_fine` | `T` | [s] The spacing of the samples inside an interval, with `FixedStride`; > 0. |
| `max_events` | `std::size_t` | Stop (success false) after this many events. |

## HybridSimulationResult

Holds a piecewise-LTI run: a `SimulationResult`'s times, states, outputs, and inputs, and the mode at each sample.

| Field | Type | Meaning |
| --- | --- | --- |
| `t` | `std::vector<T>` | Sample times. |
| `x` | `std::vector<ColVec<NX, T>>` | State at each sample. |
| `y` | `std::vector<ColVec<NY, T>>` | Output at each sample. |
| `u` | `std::vector<ColVec<NU, T>>` | Held input at each sample. |
| `mode` | `std::vector<std::size_t>` | Active mode at each sample. |
| `success` | `bool` | false when the run stopped before tf: `max_events`, an invalid mode or span, a non-finite mode, a mode whose cached ZOH map fails, or a non-advancing schedule. |
| `event_count` | `std::size_t` | Events applied. |

## PiecewiseLTI

Holds a switched plant's modes, each a continuous LTI model of the same sizes.

| Field | Type | Meaning |
| --- | --- | --- |
| `modes` | `damp::array<StateSpace<NX, NU, NY, T>, NModes>` | One continuous LTI model per mode. |

## HybridEventAction

Gives the mode, the input, and the state a piecewise-LTI run takes from an event on.

The event handler returns one, after the run has advanced exactly to the event's time. All three fields replace the current mode, input, and state: a field left out is zero (mode 0, u = 0, x = 0). To keep one, copy the callback's argument, e.g. `.x = x`.

| Field | Type | Meaning |
| --- | --- | --- |
| `mode` | `std::size_t` | Mode for the next segment. |
| `u` | `ColVec<NU, T>` | Input held over the next segment (ZOH). |
| `x` | `ColVec<NX, T>` | State for the next segment: the event's x, or its projection / reset. |

## TwoRateSimulationResult

Holds a two-rate run: a `SimulationResult`, its ticks the base ticks, and the outer law's reference at each sample.

The reference `r` is the one the outer law gave at its last tick, held between its ticks.

| Field | Type | Meaning |
| --- | --- | --- |
| `r` | `std::vector<ColVec<NR, T>>` | The reference the outer law gives the inner one, held between its ticks. |
| `base_tick_count` | `std::size_t` | The base ticks run. |
| `t` | `std::vector<T>` | Time points. |
| `x` | `std::vector<ColVec<NX, T>>` | State history. |
| `y` | `std::vector<ColVec<NY, T>>` | Output history. |
| `u` | `std::vector<ColVec<NU, T>>` | Control input history: the input the plant received, after any `InputDelay`. |
| `success` | `bool` | false when the run stopped before tf: a failed solve (nfev cap, min step, an implicit stage that did not converge) or invalid input (a period ≤ 0, an empty span, an option out of its range). |
| `t_tick` | `std::vector<T>` | [s] When each tick read the plant. |
| `reading` | `std::vector<ColVec<NY, T>>` | What it read: y there, a `sim::noisy` map's noise included. |
| `command` | `std::vector<ColVec<NU, T>>` | What it returned, which reaches the plant an `InputDelay` later. |
| `signals` | `std::vector<Signal>` | What it recorded (Recorder). |

It has every member of `SimulationResult` too.

## LogPolicy

Says how often a piecewise-LTI run records a sample.

| Value | Meaning |
| --- | --- |
| `EventsOnly` | At each event (and endpoints). |
| `FixedStride` | Every `h_fine` inside segments, plus events. |

## References

- "Digital Control of Dynamic Systems" (Franklin, Powell & Workman, 3rd ed.), multirate sampling chapter

## See also

- `Exact`
