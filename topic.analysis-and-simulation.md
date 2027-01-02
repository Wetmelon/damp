# Analysis and simulation

On your PC: simulate a controller on its plant, with noise and with loops at several rates, and compute its Bode plot, its margins, and its step response.

## Overview

This is where a law is checked before it is flashed, on the host. All of it comes with `#include <damp/workbench.hpp>`, which a host program includes in place of `damp/control.hpp`: its results are `std::vector`s, so none of it goes in firmware. The ODE integrators are the exception: `sim::RK4` and the others are in `control.hpp`, and step a model on a target too.

There are two jobs. First, analyze the model: `analysis::loop_metrics` gives a loop's gain and phase margins and its peak sensitivity, and `bode`, `nyquist`, `disk_margin`, and `gang_of_four` the rest (Frequency response and margins); `analysis::step` and `step_info` give the step of a closed loop's model (Time response and metrics).

Then simulate the law: `sim::simulate_sampled` integrates the plant, linear or not, and calls the deployed tick every period, the same `Law<kRes, float>` the sketch declares, with the delay of an `InputDelay` and the late ticks of a `TickJitter`. `sim::simulate_lti_siso` does it for a SISO law on a `StateSpace`, `simulate_two_rate` and `simulate_multirate` for loops that tick at different rates, and `simulate_piecewise_lti` for a switched converter (Simulation). `sim::noisy` and `sim::quantize` give the readings a sensor's noise and an ADC's steps (Noise and quantization).

A SIL checks what it measures. `analysis::step_info(run, channel, window, y_final)`, `error_info`, and `command_info` read a window of the run: the step, then the load, then the time the command spends on its limit. The program prints `FAIL:` and returns nonzero where a number leaves its band, so a change in behavior fails the build.

`sim::sweep` runs the same check over tolerance corners or random plants and finds the worst case, `sim::Recorder`, `write_csv`, and `write_npy` save a run to plot, and `sim::smooth` runs the firmware's Kalman filter over a log, then back (Recording, export, and sweeps). The integrators and the solvers under every simulation come last (Integrators and cached ZOH): call them yourself for an ODE with no law in it.

## Example

```cpp
// A DC motor's speed: ω' = (K·v − ω)/τ, the voltage v in, the speed ω [rad/s] out
constexpr double     kTau = 0.05;  // [s]
constexpr double     kGain = 20.0; // [rad/s per V]
constexpr StateSpace kMotor{.A = {{-1.0 / kTau}}, .B = {{kGain / kTau}}, .C = {{1.0}}};
constexpr double     kTs = 0.001;  // [s] the 1 kHz tick
constexpr double     kDelay = kTs; // [s] from the reading to the PWM: one tick

// Design: a PI with 60° of phase margin at 100 rad/s, the delay in its fit, the voltage within ±12 V
constexpr auto kPi = design::pid(
    kMotor, kTs, design::LoopShape{.crossover = 100.0, .mode = PIDMode::PI}, design::InputDelay{kDelay},
    design::ActuatorLimits{.lower = {-12.0}, .upper = {12.0}}
);

// The law the firmware flashes: its sketch declares this same Law<kPi, float>
static constinit Law<kPi, float> law;

// 1. Analyze the model: the loop broken at the motor's input, L = −C·P with the delay in P. The
//    sampled loop keeps about 58° of the 60° (the hold takes the rest) and 20 dB of gain margin
analysis::LoopSummary<double> margins() {
    const auto motor = discretize(kMotor, kTs, design::InputDelay{kDelay});
    auto       pi = *select(kPi.to_state_space(), 0, 1); // the PI from the speed to the voltage
    pi.C = -pi.C;
    pi.D = -pi.D;
    const auto loop = *series(motor.sys, pi);
    return analysis::loop_metrics(loop, analysis::geomspace(1.0, 3000.0, 600));
}

// 2. Simulate the deployed tick: the motor integrated at 10 kHz under the float law at 1 kHz, its
//    voltage a tick late, a step to 100 rad/s at 0 and a load that takes 2 V at 0.2 s. The step asks
//    for more than 12 V: the law holds its integral on the limit, so it overshoots little
sim::SimulationResult<1, 1, 1> run() {
    const auto motor = [](double t, const ColVec<1>& x, const ColVec<1>& v) {
        const double load = t >= 0.2 ? 2.0 : 0.0; // [V] the load torque, as the voltage it takes
        return ColVec{(kGain * (v[0] - load) - x[0]) / kTau};
    };
    const auto                 read = [](const ColVec<1>& x) { return x; };
    const auto                 tick = [](double, const ColVec<1, float>& y) { return law.step(100.0F, y[0]); };
    const sim::FixedStepSolver solver(sim::RK4<1>{}, 1e-4);
    return sim::simulate_sampled(motor, read, tick, solver, kTs, ColVec{0.0}, {0.0, 0.4}, design::InputDelay{kDelay});
}

// 3. Measure the run, as a SIL does before it prints FAIL: the step, the load, and the voltage
struct Measured {
    analysis::StepInfo<>    step;  // the step to 100 rad/s over its first 0.2 s: settled within 0.1 s
    analysis::ErrorInfo<>   load;  // the speed the load takes, and when it is back within 1 rad/s
    analysis::CommandInfo<> volts; // what the PWM sees: its peak, and the time on the 12 V limit
};

Measured measure(const sim::SimulationResult<1, 1, 1>& r) {
    return {
        .step = analysis::step_info(r, 0, {0.0, 0.2}, 100.0),
        .load = analysis::error_info(r, 0, {0.2, 0.4}, 100.0, {.error = 1.0}),
        .volts = analysis::command_info(r, 0, {0.0, 0.4}, {.lower = {-12.0}, .upper = {12.0}}),
    };
}
```

## Blocks

| Block | What it does |
| --- | --- |
| Frequency response and margins | Computes frequency responses and margins: Bode, Nyquist, Nichols, singular values, loop metrics, and Middlebrook's impedance test. Computes disk margins, the gain and phase variation a loop tolerates at once, SISO and loop-at-a-time MIMO. Forms the gang of four and gang of seven, the closed-loop maps of a plant and its controller, as state-space models. Computes the DC gain and the H2 and H∞ norms of a state-space model. Computes open-loop poles, damping and natural frequency, pole-zero maps, and the root locus. |
| Time response and metrics | Simulates step, impulse, and arbitrary-input (lsim) responses, and measures them with `step_info` and `response_info`. Measures a simulation's run: a response on a channel and a window, its error, and the command. Builds sample axes for host analysis: linspace, geomspace, and arange. |
| Simulation | Simulates a law closed around its plant, on the host. Simulates a piecewise-LTI plant driven by events, with an exact ZOH between them. Simulates a closed loop whose laws tick at different rates. Sets what a sampled simulation records, and makes its ticks fire late. |
| Noise and quantization | Adds noise to simulated readings, from random numbers that are the same on every compiler for one seed. Quantizes a SIL's readings as a uniform ADC does. |
| Recording, export, and sweeps | Records named signals from a tick while a sampled simulation runs, and names a run's signals. Writes an array of doubles as a NumPy .npy file. Writes a simulation's whole trace to a CSV or a .npy file in one call. Runs one SIL over many cases: the corners of a tolerance table, hardware variants, or operating points. Smooths a log with a Kalman filter: the estimate at each step from every reading, before and after it. |
| Integrators and cached ZOH | Integrates an ODE with a fixed step: Euler, BDF2, TR-BDF2, trapezoidal, Runge–Kutta, and Dormand–Prince. Solves an ODE over a time span with a fixed or an adaptive step, and keeps its trajectory. Steps a continuous LTI plant with a cached ZOH map: the matrix exponential once, then many steps. |

## Options

| Option | What it does |
| --- | --- |
| `LogStride` | Records every n-th integration step of a sampled simulation, and the last of each control period. |
| `TickJitter` | Fires each tick of a sampled simulation late, by a seeded random time up to a peak. |

Its designs take others too, which several topics share: they are under options and specs.
