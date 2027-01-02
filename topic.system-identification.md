# System identification

Fit a model to a step test, a relay test, or a frequency response, fit friction, and fit parameters by recursive least squares while the loop runs.

## Overview

This topic fits a model to a plant, from a test you run or while the loop runs. A test is offline: you excite the plant on purpose, and the model it gives goes to a design once. Online estimation runs beside the loop on the data the loop already makes, and its estimate is only as good as that data's excitation. The estimators that an adaptive law follows are under Adaptive control.

Which method to use depends on what you want from the model:

| What you want | What to run | Where it goes |
| --- | --- | --- |
| A PID tuned with no model at all | `design::relay_test`, which needs no tuning of its own and holds the plant near its point | Its `Ultimate` to `design::pid` with `LoopShape`, or with `AMIGO` when an asymmetric relay also measured the static gain |
| A PID on a plant that settles | A step test, fitted with `design::fit_fopdt` | Its `FOPDT` to `design::pid` with `SIMC` |
| A PID on a plant that is hard to model, such as a flexible axis | A sine sweep into a `FrequencyResponseEstimator` | Its table to `design::pid` with `LoopShape` |
| A resonance | A `FrequencyResponseEstimator`, then `design::extract_modes` | `design::notch` |
| A swing or a ringing, on a machine that cannot run a sweep | The machine left to ring after a move or a push, fitted with `design::fit_ring_down` | Its `.mode` to `design::input_shaper`, or its frequency to `design::notch` |
| A loop's margins, measured | A `FrequencyResponseEstimator` | `design::margins_from_frf` |
| Friction | The steady forces of a speed sweep, in `design::fit_friction` | `stribeck_force`, as feedforward |
| Other parameters that drift in service | `RLS` on your own regression, with derivatives from a `StateVariableFilter` | Your own redesign |

A `StateVariableFilter` (`design::state_variable_filter`) filters the input and the output alike, so the regression's terms stay consistent. Pass the command apart from the readings, `f.step({y}, {u})`, because it is held over the period and they are not.

Every method needs the plant excited: a constant command at steady state carries no information. The signals of the next topic, Test signals, go on top of the operating command. Online, check the trace of `state().covariance` on an `RLS` before you act on its estimate.

The fits take fixed-size arrays, so they run on a log on the host, in a `constexpr` design on recorded data, or on the target after a test, in float, as this page's example does: a step test on a heater, its fit, and the PI tuned on it.

## Example

```cpp
// A heater whose model is unknown: the power u [%] holds the temperature y [°C] at rest on 20 %.
// A step test measures it, a fit gives its first-order-plus-dead-time model, and a PI is tuned on that.
constexpr double kTs = 0.2;      // [s]
constexpr size_t kRecord = 1200; // samples recorded: 4 min, well past the heater's settling
constexpr size_t kLead = 10;     // samples at rest before the step, which give the point it starts from
constexpr float  kHold = 20.0F;  // [%] the power that holds the heater at rest

// The test signal: 10 % above the hold, for the whole record
constexpr auto kStep = design::step({.amplitude = 10.0, .min_hold = 240.0, .max_hold = 240.0}, kTs);

// On the target, in float: the step, the record, and a PI with no gains until the fit gives them
static constinit Step                              excitation{kStep.as<float>()};
static constinit damp::array<float, kRecord>       t_rec{}; // [s]
static constinit damp::array<float, kRecord>       u_rec{}; // [%]
static constinit damp::array<float, kRecord>       y_rec{}; // [°C]
static constinit size_t                            k = 0;
static constinit PIController<float, Holds::point> pid{}; // about a point: its reading, setpoint, and power absolute

// Each tick of the test: record the reading, and return the power to apply over the coming period
float test_tick(float y) {
    const float u = k < kLead ? kHold : kHold + excitation.step(); // the step on top of the hold
    t_rec[k] = static_cast<float>(kTs) * static_cast<float>(k);
    u_rec[k] = u;
    y_rec[k] = y;
    ++k;
    return u;
}

// Once the record is full: K, L, and τ from the step, and SIMC's PI on them, about the point the test
// started from, within the heater's range
bool tune() {
    const auto                   fit = design::fit_fopdt(t_rec, u_rec, y_rec);
    const design::ActuatorLimits heater{.lower = {0.0F}, .upper = {100.0F}};
    return fit && pid.set_gains(design::pid(fit.model, static_cast<float>(kTs), design::SIMC{}, heater, fit.point));
}

// Then each tick: the PI on the heater
float control(float setpoint, float y) {
    return pid.step(setpoint, y);
}
```

## Designs

| Design | What it does |
| --- | --- |
| `relay_test` | Designs Åström and Hägglund's relay-feedback experiment, which finds a plant's ultimate point. |
| `fit_fopdt` | Fits the model $K e^{-Ls}/(\tau s + 1)$ to a step test: the plant at rest, then the input stepped once and held while the output settles. |
| `fit_ring_down` | Measures how a machine vibrates on its own: a load that swings on a cable, or an arm that shakes after a stop. |
| `frequency_response_estimator` | Designs a frequency-response estimator, which measures a plant's response G(j2πf) at a table of frequencies from its input and output samples, with the coherence of each point. |
| `fit_friction` | Fits the Stribeck friction curve of an axis to the forces that hold it at a set of steady speeds. |
| `rls` | Designs a recursive least squares (RLS) estimator for a linear-in-parameters regression $y = \phi^\top \theta + e$ with `NP` parameters. |
| `state_variable_filter` | Designs a state-variable filter, which gives a signal's filtered value and its first and second derivatives without differentiating it. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `RelayAutotuner` | Runs a relay-feedback test, which measures a plant's ultimate gain and period from the limit cycle it drives. |
| `FrequencyResponseEstimator` | Measures a plant's frequency response at a table of frequencies, from its input and output samples. |
| `RLS` | Runs a recursive least squares estimator, which fits a linear regression's NP parameters to one sample at a time. |
| `StateVariableFilter` | Runs a state-variable filter on several signals at once, for their filtered values and first two derivatives. |

## More functions

| Function | What it does |
| --- | --- |
| `extract_frf_features` | Extracts the resonances and the anti-resonances of a measured frequency response in one call. |
| `extract_modes` | Extracts the resonances of a measured frequency response, with the frequency, the damping ratio, and the gain of each. |
| `extract_valleys` | Extracts the anti-resonances of a measured frequency response, with the frequency, the damping ratio, and the gain of each, each a `ResonantMode` whose `.gain` is the valley's depth. |
| `margins_from_frf` | Computes the gain and phase margins of a loop from its measured frequency response. |

## Options

| Option | What it does |
| --- | --- |
| `LimitCycle` | Configures how many half-periods a relay test discards and averages, and the period-spread tolerance used to declare the oscillation settled. |
| `Timeout` | Sets the maximum duration a relay-feedback experiment may run before failing. |

## Specs

| Spec | What it does |
| --- | --- |
| `RLSGains` | Specifies a recursive least-squares estimator's memory time constant τ and initial covariance scale p₀. |
| `RelayTestSpec` | Specifies the relay amplitudes and hysteresis for a relay-feedback experiment. |
| `ModeExtractorSpec` | Sets which peaks and valleys the extraction keeps from a measured frequency response. |
| `StateVariableFilterSpec` | Sets a state-variable filter by its cutoff, the frequency of its triple pole. |
| `MultiSineSpec` | Sets the tones of a multi-sine: the amplitude, frequency, and phase of each. |
| `SteppedSineSpec` | Sets a stepped sine's table of frequencies, its amplitude, and how many periods of each it runs. |

Its designs take others too, which several topics share: they are under options and specs.
