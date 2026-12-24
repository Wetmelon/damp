# Identification and adaptation

Recursive least squares, first-order plants, friction, the derivatives of a signal for a regression, drift monitoring, relay autotuning, and frequency-response measurement.

This topic fits a model to a plant, from a test you run or while the loop runs. A test is offline: you excite the plant on purpose, and the model it gives goes to a design once. Online estimation runs beside the loop on the data the loop already makes, and its estimate is only as good as that data's excitation.

Which to reach for depends on what you know. With no model at all and a PID to tune, run a relay test, `design::relay_test`: it needs no tuning of its own, holds the plant near its point, and its `Ultimate` goes to `design::pid` with `LoopShape`, or with `AMIGO` when an asymmetric relay also measured the static gain. For a plant that settles, record a step test and fit it with `design::fit_fopdt`, then tune with `SIMC` on its `FOPDT`. For a resonance or a loop's margins, measure the frequency response with a `FrequencyResponseEstimator`, then call `design::extract_modes` for a `design::notch`, or `design::margins_from_frf`. For friction, `design::fit_friction` takes the steady forces of a speed sweep. For parameters that drift in service, run `RLS` on your own regression, with the derivatives it needs from a `StateVariableFilter` (`design::state_variable_filter`), which filters the input and the output alike, so the regression's terms stay consistent, or `FirstOrderPlantEstimator` for a gain and a time constant, with a `ParameterDriftMonitor` to say when the plant has moved and an `AdaptationGate` to decide when to apply the new estimate.

Every method needs the plant excited: a constant command at steady state carries no information. The signals of the next topic, Test signals, go on top of the operating command. Online, check `valid()`, which says the estimate is physically plausible, and the confidence (`confidence()`, or the trace of `state().covariance` on an `RLS`) before you act on an estimate.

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
    const auto fit = design::fit_fopdt(t_rec, u_rec, y_rec);
    return fit && pid.set_gains(design::pid(fit.model, static_cast<float>(kTs), design::SIMC{.tau_c = fit.model.L}, design::ActuatorLimits{.lower = {0.0F}, .upper = {100.0F}}, fit.point));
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
| `frequency_response_estimator` | Designs a frequency-response estimator, which measures a plant's response G(j2πf) at a table of frequencies from its input and output samples, with the coherence of each point. |
| `fit_friction` | Fits the Stribeck friction curve of an axis to the forces that hold it at a set of steady speeds. |
| `rls` | Designs a recursive least squares (RLS) estimator for a linear-in-parameters regression $y = \phi^\top \theta + e$ with `NP` parameters. |
| `state_variable_filter` | Designs a state-variable filter, which gives a signal's filtered value and its first and second derivatives without differentiating it. |
| `first_order_plant_estimator` | Designs an online grey-box estimator for a first-order plant $\tau \dot y + y = K u$. |
| `parameter_drift_monitor` | Designs a monitor that detects when the plant has moved away from its model. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `RelayAutotuner` | Runs a relay-feedback test, which measures a plant's ultimate gain and period from the limit cycle it drives. |
| `FrequencyResponseEstimator` | Measures a plant's frequency response at a table of frequencies, from its input and output samples. |
| `RLS` | Runs a recursive least squares estimator, which fits a linear regression's NP parameters to one sample at a time. |
| `StateVariableFilter` | Runs a state-variable filter on several signals at once, for their filtered values and first two derivatives. |
| `FirstOrderPlantEstimator` | Estimates a first-order plant's gain K and time constant τ online, from its output and input samples. |
| `ParameterDriftMonitor` | Detects when a plant has moved away from its model, by comparing a fast average of the model's residual with a slow one. |
| `AdaptationGate` | Decides whether a new set of parameter estimates is safe to apply, from its confidence and its change. |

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
| `ParameterLimits` | Projects a recursive least-squares parameter estimate θ into element-wise bounds after each update. |
| `LimitCycle` | Configures how many half-periods a relay test discards and averages, and the period-spread tolerance used to declare the oscillation settled. |
| `Timeout` | Sets the maximum duration a relay-feedback experiment may run before failing. |

## Specs

| Spec | What it does |
| --- | --- |
| `RLSGains` | Specifies a recursive least-squares estimator's memory time constant τ and initial covariance scale p₀. |
| `FirstOrderPlantEstimatorSpec` | Specifies the RLS memory, prior covariance, and confidence scaling for a first-order plant estimator. |
| `ParameterDriftMonitorSpec` | Specifies the fast and slow averaging time constants and alarm threshold for a residual drift monitor. |
| `RelayTestSpec` | Specifies the relay amplitudes and hysteresis for a relay-feedback experiment. |
| `ModeExtractorSpec` | Sets which peaks and valleys the extraction keeps from a measured frequency response. |
| `StateVariableFilterSpec` | Sets a state-variable filter by the frequency of its triple pole. |
| `MultiSineSpec` | Sets the tones of a multi-sine: the amplitude, frequency, and phase of each. |
| `SteppedSineSpec` | Sets a stepped sine's table of frequencies, its amplitude, and how many periods of each it runs. |

These are the ones only designs of Identification take. The rest are under options and specs.
