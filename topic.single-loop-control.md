# Single-loop control

Controllers with one input and one reading: PID, PR for a sine, lead-lag, ADRC, the Smith predictor for a long dead time, and repetitive control.

## Overview

A single loop has one input and one reading, and its law is tuned from what you know of the plant. Start with a PID, the law for most loops.

| What you have | What to use |
| --- | --- |
| A temperature, a speed, a pressure, or a level to hold | `design::pid` |
| A sine at a known frequency, such as a grid current in a stationary frame | `design::pr`, with a resonator per harmonic under `Harmonics` |
| A model of the plant, and a loop to shape at a crossover you choose | `design::lead`, `lag`, or `lead_lag` |
| A plant you know only by its order and its input's gain | `design::adrc`, whose observer estimates the rest and cancels it |
| A dead time longer than the plant's lag, on a stable plant | `design::smith_predictor`, which takes the dead time out of the feedback |
| A periodic disturbance and its harmonics | `design::repetitive`, added to any of these laws |
| An outer loop around an inner one | `design::cascade` |
| One actuator shared by a normal law, an experiment, and a backup | `SwitchedController` |

A PID starts from a model and a rule. The model is what a test gives you, and the rule turns it into gains:

| What you have | Rule for `design::pid` |
| --- | --- |
| A step test: an `FOPDT`, which `design::fit_fopdt` fits to the log | `SIMC{}`, tight control at a closed-loop time constant τc of the loop's dead time, `SIMC{.tau_c}` with a larger τc, slower and more robust, or `AMIGO` with nothing to choose |
| A relay test: an `Ultimate`, from `design::relay_test` | `LoopShape{.phase_margin}`, or `AMIGO` when the test also gave the static gain |
| A sine sweep: the table of a `FrequencyResponseEstimator` | `LoopShape{.crossover, .phase_margin}`, for a crossover between two of the measured frequencies |
| The plant, as a `StateSpace` or a `TransferFunction` | `LoopShape{.crossover, .phase_margin}`, where the design certifies the loop as it runs |

A `constexpr` design deploys as `static constinit Law<kRes, float> law;`, and the interrupt ticks `u = law.step(r, y)`. A design made at start-up, from a test the target ran, deploys as a `PIDController`, as in the example below. The folder examples/control/pid runs one through a SIL, and its derivation says where the bands it checks come from.

Every law here takes its limits as options of the same call: `ActuatorLimits` on the command and `ActuatorRateLimits` on its rate. The law clamps its command into them and holds its memory against the clamp, so an integral or a resonator does not wind up. A clamp after the law, which it cannot see, is reported with `back_calculate(u_sat)`, and `track(u, r, y)` takes the place of `step` while another source drives the plant (Bumpless transfer says which laws then start from `u`). `InputDelay` gives the loop's delay to the designs that take a plant, and `OperatingPoint` the point a test ran at, so the law reads and returns absolute values. The Guide explains each of these once for every law.

For a plant with several states to feed back, inputs that move the same outputs, or an unstable plant such as a pendulum, go to State feedback. MPC plans the command under limits on outputs and states, where a SISO law can only clamp it.

## Example

```cpp
// An oven, ticked each second: the heater's power u [%] in, its temperature y [°C] out.
constexpr float  kTs = 1.0f; // [s]
constexpr size_t kLog = 400; // samples of the step test

// The step test, logged on the target: the heater held at 20 % until the oven rests, then stepped
// to 35 %, and the time, the power, and the temperature logged each tick until it settles again.
struct StepLog {
    damp::array<float, kLog> t{};
    damp::array<float, kLog> u{};
    damp::array<float, kLog> y{};
};

// The law, made at start-up from the log. The fit gives K, L, and τ, and the point the test started
// from: 20 % and the temperature the oven rested at. Designed about that point, the PI reads the
// temperature and returns the power as they are, absolute, and at the point it commands 20 %.
// SIMC{} is the rule's tight setting, τc = L, and the power is clamped to 0–100 %. A fit that failed has
// K = 0, which the design refuses: the law is then not valid(), and returns 0, the heater off.
PIController<float, Holds::point> oven_law(const StepLog& log) { // a PI about the step test's point
    const auto fit = design::fit_fopdt(log.t, log.u, log.y);
    return design::pid(
        fit.model, kTs, design::SIMC{}, design::ActuatorLimits{.lower = {0.0f}, .upper = {100.0f}},
        fit.point
    );
}

// Each tick: the temperature in, the power out, inside 0–100 %. Asked for 70 °C from 32 °C, the
// heater runs flat out for about 40 s, and the integral holds against the clamp: the oven reaches
// 70 °C without overshoot. The same PI clamped after the law, where it cannot see the clamp, winds
// up and overshoots by 7 °C: report such a clamp with back_calculate(u_sat).
float tick(PIController<float, Holds::point>& law, float setpoint, float temperature) {
    return law.step(setpoint, temperature);
}
```

## Designs

| Design | What it does |
| --- | --- |
| `pid` | Designs a PID controller from what you know of the plant, or from gains you already have, deployed at `Ts`. |
| `pr` | Designs a proportional-resonant (PR) controller, the AC counterpart of a PI. |
| `lead` | Designs a lead compensator, which adds phase at the crossover to raise the phase margin and speed up the response. |
| `lag` | Designs a lag compensator, which raises the loop's gain below the crossover to shrink the steady-state error, and leaves the crossover where it is. |
| `lead_lag` | Designs a lead-lag compensator, which shapes a loop at one crossover: a lead for the phase margin and a lag for the gain below it. |
| `adrc` | Designs a linear active disturbance rejection controller (ADRC), which estimates everything that acts on a plant besides its own input, and cancels it. |
| `smith_predictor` | Designs a Smith predictor, the dead-time compensator for a single loop whose delay spans many samples. |
| `repetitive` | Designs a plug-in repetitive controller, which rejects a periodic reference or disturbance and all its harmonics with one delay loop. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `PIDController` | Runs a PID controller with two degrees of freedom, or the P, the PI, or the PD within it. |
| `PRController` | Runs a proportional-resonant (PR) controller, which tracks a sine at its resonance without steady-state error. |
| `LeadLagController` | Runs a lead-lag compensator, first-order sections in series, on the tracking error. |
| `SmithPredictor` | Runs a Smith predictor: a primary controller on the plant's output with the dead time taken out of the feedback. |
| `RepetitiveController` | Runs a repetitive controller beside a base controller, and learns the correction that cancels a periodic error. |
| `SwitchedController` | Switches one command between three SISO controllers, a normal one, an experiment, and a backup, without a bump. |

## More functions

| Function | What it does |
| --- | --- |
| `damping_ratio_from_overshoot_percent` | Converts the overshoot you allow in a step response to a damping ratio, for a rule that takes one, such as `design::PolePlacement`. |
| `phase_margin_from_damping_ratio` | Converts the damping ratio you want of the closed loop to a phase margin, for a rule that takes one, such as `design::LoopShape`. |

## Options

| Option | What it does |
| --- | --- |
| `ActuatorRateLimits` | Bounds how fast the command moves, its slew rate, per input, in the input's units per second. |
| `IntegralLimits` | Bounds the integral's own share of the command, per input, in the command's units. |
| `SetpointWeights` | Weights the reference in the terms beside the integral: a PID's proportional and derivative terms, or an LQ law's feedforward. |
| `Handover` | Makes the return from `track()` bumpless: the command starts at the tracked input and fades to the law's own with time constant `fade_time`. |
| `MeasurementFilter` | Puts the filter that runs on the reading in the loop the design tunes and checks. |
| `Require` | Refuses a design whose loop misses the margins given, with `DesignStatus::margins_not_met`. |
| `DerivativeFilter` | Filters a PID's derivative term with a first-order lag, K_d·s/(1 + T_f·s). |
| `AntiWindup` | Sets how fast a law's integral term unwinds after a clamp. |
| `Harmonics` | Adds a parallel resonator at each listed harmonic of ω₀, such as `Harmonics{1, 5, 7}`. |
| `BinomialFilter` | Filters a repetitive controller's internal model with a zero-phase binomial FIR, which rolls its gain off at the high harmonics. |

## Specs

| Spec | What it does |
| --- | --- |
| `SIMC` | Tunes a PID on an `FOPDT` model by Skogestad's internal-model rule, Kp = τ/(K(τc + L)) and Tᵢ = min(τ, 4(τc + L)), with the hold's half period in L. |
| `AMIGO` | Tunes a robust PI (M_s ≈ 1.4) on an `FOPDT` model, or on a relay test's ultimate point and static gain, by Åström and Hägglund's rule. |
| `LoopShape` | Shapes the open loop C·P to cross the unit circle at ωc with a given phase margin. |
| `PolePlacement` | Places the closed-loop poles of a first- or second-order plant in closed form: the roots of s² + 2ζωn·s + ωn² and, with ωᵢ > 0, the integrator's pole at −ωᵢ. |
| `Parallel` | Gives a PID the gains you already have, in parallel form Kp + Kᵢ/s + K_d·s, in place of a model and a rule. |
| `Standard` | Gives a PID the gains you already have, in standard (ISA) form Kp(1 + 1/(Tᵢ·s) + T_d·s), so Kᵢ = Kp/Tᵢ and K_d = Kp·T_d. |
| `FOPDT` | Models a plant as first order plus dead time, K·exp(−Ls)/(τs + 1), which a step test fits and `SIMC` and `AMIGO` tune. |
| `Ultimate` | Specifies a relay test's ultimate point, the gain `.Ku` and the period `.Tu` at which the loop oscillates, and the plant's static gain `.K`. |
| `PRSpec` | Sets a proportional-resonant controller's proportional gain, resonant gain, resonant frequency, and bandwidth. |
| `LeadLagSpec` | Specifies a lead and a lag in series at one crossover frequency. |
| `LeadSpec` | Specifies a lead compensator by its peak phase boost and target crossover frequency. |
| `LagSpec` | Specifies a lag compensator by its crossover, its DC gain boost, and how far below the crossover it sits. |
| `LeadLagGains` | Specifies one first-order lead-lag section by its gain, zero, and pole: C(s) = K(s + z)/(s + p). |
| `ADRCSpec` | Specifies a linear ADRC law by its controller bandwidth ωc, observer bandwidth ωo, and plant input gain b₀. |
| `RepetitiveSpec` | Specifies a repetitive controller's fundamental frequency, learning gain, robustness filter DC gain, and phase lead. |
| `Poles` | Places the closed-loop poles, in place of an LQ cost or a PID tuning rule. |

Its designs take others too, which several topics share: they are under options and specs.
