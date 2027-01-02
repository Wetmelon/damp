# Cascade control

Run one loop inside another, such as a current loop inside a speed loop, as one controller. Add a feedforward, a setpoint filter, a notch, or a disturbance observer to a controller.

## Overview

A law and what goes around it, a second law, a filter, or a map, deploy as one `Law` with one `step`. Where a stage after the law changes its command, the actuator's limits go to the whole and not to the law. Each part's memory is held against them, so none winds up behind a clamp it cannot see.

| What you want | What to use |
| --- | --- |
| An outer loop around an inner one, such as a speed loop around a current loop | `design::cascade`, with `design::close_loop` for the model that the outer law is designed on |
| A setpoint smoothed ahead of the law | `design::prefilter` |
| A notch, a low-pass, or a lead on the law's command | `design::series` |
| A disturbance observer, a repetitive controller, or a resonant term beside the law | `design::augment` |
| A feedforward of the reference | `design::feedforward` |
| An actuator with a dead zone, or a gain that varies over its range | `design::actuator_map` |
| A part of its own for each command or reference of the law | `design::per_channel`, inside the calls above |

`design::cascade` runs an outer law around an inner one, each of any kind and any number of inputs, as one `Law`: the outer law's commands are the inner law's references. Design the outer law on the closed inner loop that `design::close_loop` returns, and give the cascade that loop. It runs each law at its period, and while the inner law is on a limit, on its command or on a state or an output, the outer law holds where the inner loop is, so neither winds up. A `Separation` refuses a cascade whose inner loop is not some times faster than its outer one.

`design::prefilter` puts a filter on a law's reference, and the two deploy as one `Law` with the contract of any law. The filter is outside the feedback loop, so it shapes the answer to a setpoint and leaves the margins and the answer to a load as they are.

`design::series` puts a filter on a law's command, such as a notch at a resonance of the plant, and the actuator's limits after it. The law is held against that clamp through the filter, so it does not wind up. Behind a filter that rings, a low-pass with a Q above 1, give the law a tracking time of `Q/(π·f_c)` or more, or none. Give the `ActuatorLimits` to `design::series` and not to the law: the plant gets the filter's output. This filter is inside the feedback loop, so tune the law with it, as a `MeasurementFilter` of `design::pid`.

`design::augment` adds controllers that run beside a law to its command, a disturbance observer, a repetitive controller, or a PR at a harmonic, and clamps the sum. Each part is told of its own share of what the clamp cut off, so none winds up. Give the `ActuatorLimits` to `design::augment` and not to the parts. The terms are in the feedback loop, so its margins are not the law's own: `design::loop_margins` measures them, for every term but a repetitive controller.

`design::feedforward` adds a gain on the reference, or a filter of it, to a law's command, and clamps the sum. A step of the reference then moves the actuator at once, and the law's margins and its answer to a disturbance stay its own. Give the `ActuatorLimits` to `design::feedforward` and not to the law.

`design::actuator_map` goes last, where the actuator has a dead zone or a gain that varies over its range. The law asks in its own unit, such as a flow, and the tick returns the actuator's command, such as a coil current. The limits are the actuator's, in its own unit, and the law is told what the actuator gives there, so its integral holds. The proportional valve example moves a hydraulic cylinder this way.

On a law with several commands or references, `design::per_channel` lists one part for each: a filter per command for `design::series`, one per reference for `design::prefilter`, and a curve or a dead zone per command for `design::actuator_map`. `design::Through{}` leaves a channel as it is, and costs nothing. `design::feedforward` takes a matrix there, a row for each command and a column for each reference. Each command is clamped on its own, and the law is told of all of them at once.

| On a law with | One channel | Several |
| --- | --- | --- |
| `design::series` | `series(law, notch, limits)` | `series(law, per_channel(notch, Through{}), limits)` |
| `design::prefilter` | `prefilter(law, smooth)` | `prefilter(law, per_channel(smooth, smooth))` |
| `design::actuator_map` | `actuator_map(law, curve, zone, limits)` | `actuator_map(law, per_channel(curve, curve), per_channel(zone, Through{}), limits)` |
| `design::feedforward` | `feedforward(law, 2.0, limits)` | `feedforward(law, Matrix{{2.0, 0.0}, {0.1, 1.5}}, limits)` |

## Example

```cpp
// A DC motor's drive: a current loop at 10 kHz inside a speed loop at 1 kHz.
// x = y = [current A, speed rad/s], u = the voltage. The current loop sees the winding alone.
constexpr double     kTs = 1e-4; // [s] the current loop's period
constexpr StateSpace kMotor{
    .A = Matrix{{-1000.0, -50.0}, {500.0, -0.1}},
    .B = Matrix{{1000.0}, {0.0}},
    .C = Matrix{{1.0, 0.0}, {0.0, 1.0}},
};
constexpr StateSpace kWinding{.A = Matrix{{-1000.0}}, .B = Matrix{{1000.0}}, .C = Matrix{{1.0}}};

// The inner law, and its loop closed on the motor: the plant that the speed law is designed on, one tick in 10
constexpr auto kCurrent = design::pid(kWinding, kTs, design::PolePlacement{.omega_n = 3000.0}, design::ActuatorLimits{.lower = -24.0, .upper = 24.0});
constexpr auto kInner = design::close_loop(kMotor, kCurrent, design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{10});

// The outer law commands a current, inside ±5 A
constexpr auto kSpeed = design::pid(kInner, design::LoopShape{.crossover = 200.0, .mode = PIDMode::PI}, design::ActuatorLimits{.lower = -5.0, .upper = 5.0});

// The two as one law, refused where the current loop is not 5 times faster than the speed loop. A filter on
// its reference takes the overshoot out of a step, and leaves the answer to a load as it is.
constexpr auto                      kLoops = design::cascade(kSpeed, kInner, design::Separation{.min_ratio = 5.0});
constexpr auto                      kDrive = design::prefilter(kLoops, design::lowpass_1st({.cutoff = 10.0}, kTs));
static constinit Law<kDrive, float> drive;

// Each tick of the current loop. The speed loop runs on one in 10, and holds while the voltage or the current is at a limit.
float tick(float speed_ref, float speed, float current) { return drive.step(speed_ref, speed, current); }
```

## Designs

| Design | What it does |
| --- | --- |
| `cascade` | Runs an outer law around an inner one, each of any kind and of any number of inputs and outputs, as one law. |
| `close_loop` | Closes a designed inner law on its plant, and gives the closed loop as the plant of an outer design. |
| `prefilter` | Puts a filter on a law's reference, so that a step of the setpoint reaches the law smoothed. |
| `series` | Puts a filter on a law's command, ahead of the actuator's limits, and keeps the law from winding up behind both. |
| `augment` | Adds terms that run beside a law to its command, u = `u_fb`(r, y) + Σ uᵢ, and clamps the sum. |
| `feedforward` | Adds a feedforward of the reference to a law's command, u = F(r) + `u_fb`(r, y), and clamps the sum, so that a step of the reference moves the actuator at once and the law corrects what is left. |
| `actuator_map` | Puts the inverse of an actuator's dead zone, of its curve, or of both after a law. |
| `per_channel` | Lists a filter, an actuator curve, or a dead zone for each channel of a controller with several commands or references. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `Cascade` | Runs an outer law and the inner law it commands, as `design::cascade` designs them. |
| `Prefilter` | Runs a law on a filtered reference, as `design::prefilter` designs it. |
| `Series` | Runs a law, a filter on its command, and the actuator's limits, as `design::series` designs them. |
| `Sum` | Runs a controller and what `design::augment` or `design::feedforward` adds to its command, inside the limits of the actuator. |
| `Feedforward` | Runs a controller and a feedforward from its references to its commands, inside the limits of the actuators. |
| `ActuatorMap` | Runs a law and the inverse of its actuator's dead zone and curve, inside the actuator's limits, as `design::actuator_map` designs them. |
| `PerChannel` | Runs a filter for each entry of a vector, as `design::per_channel` lists them. |

## Options

| Option | What it does |
| --- | --- |
| `ActuatorRateLimits` | Bounds how fast the command moves, its slew rate, per input, in the input's units per second. |
| `ActuatorCurve` | Gives the curve of an actuator whose gain varies: what it does, in the law's unit, at each of its own commands. |
| `DeadZone` | Gives the edges of an actuator's dead zone, the commands around 0 that do not move it. |
| `Separation` | Refuses a cascade whose inner loop is not at least `min_ratio` times faster than its outer loop. |
| `DrivenReferences` | Selects the inner-loop references that the outer command drives, as in `DrivenReferences{0}`. |
| `InnerOutputs` | Selects the plant outputs that the inner law reads, as in `InnerOutputs{0}`. |
| `OuterOutputs` | Selects the plant outputs that the outer law reads, as in `OuterOutputs{1}`. |
| `InnerTicks` | Sets the number of inner-loop ticks per outer-loop tick, as in `InnerTicks{10}`. |

## Specs

| Spec | What it does |
| --- | --- |
| `Through` | Leaves a channel without a filter, a curve, or a dead zone, in the list of `design::per_channel`. |

Its designs take others too, which several topics share: they are under options and specs.
