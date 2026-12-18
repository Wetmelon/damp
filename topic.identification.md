# Identification

Recursive least squares, first-order plants, friction, relay autotuning, and frequency-response measurement.

## Designs

| Design | What it does |
| --- | --- |
| `rls` | Designs a recursive least-squares (RLS) estimator for a linear-in-parameters regression $y = \phi^\top \theta + e$ with `NP` parameters. |
| `first_order_plant_estimator` | Designs an online grey-box estimator for a first-order plant $\tau \dot y + y = K u$. |
| `parameter_drift_monitor` | Designs a monitor that detects when the plant has moved away from its model. |
| `relay_test` | Designs Åström and Hägglund's relay-feedback experiment, which finds a plant's ultimate point. |
| `fit_friction` | Fits the Stribeck friction curve of an axis to the forces that hold it at a set of steady speeds. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `RLS` | Runs a recursive least-squares estimator, which fits a linear regression's NP parameters to one sample at a time. |
| `FirstOrderPlantEstimator` | Estimates a first-order plant's gain K and time constant τ online, from its output and input samples. |
| `ParameterDriftMonitor` | Detects when a plant has moved away from its model, by comparing a fast average of the model's residual with a slow one. |
| `AdaptationGate` | Decides whether a new set of parameter estimates is safe to apply, from its confidence and its change. |
| `RelayAutotuner` | Runs a relay-feedback test, which measures a plant's ultimate gain and period from the limit cycle it drives. |
| `FrequencyResponseEstimator` | Measures a plant's frequency response at a table of frequencies, from its input and output samples. |
| `LuGre` | Runs the `LuGre` friction model, which covers presliding and breakaway as well as steady sliding. |

## More functions

| Function | What it does |
| --- | --- |
| `extract_frf_features` | Extracts the resonances and the anti-resonances of a measured frequency response in one call. |
| `extract_modes` | Extracts the resonances of a measured frequency response, with the frequency, the damping ratio, and the gain of each. |
| `extract_valleys` | Extracts the anti-resonances of a measured frequency response, with the frequency, the damping ratio, and the gain of each. |
| `margins_from_frf` | Computes the gain and phase margins of a loop from its measured frequency response. |

## Options

| Option | What it does |
| --- | --- |
| `ParameterLimits` |  |
| `LimitCycle` |  |
| `Timeout` |  |

## Specs

| Spec | What it does |
| --- | --- |
| `RLSGains` | Specifies a recursive least-squares estimator's memory time constant τ and initial covariance scale p₀. |
| `FirstOrderPlantEstimatorConfig` | Specifies the RLS memory, prior covariance, and confidence scaling for a first-order plant estimator; Ts is passed separately. |
| `ParameterDriftMonitorSpec` | Specifies the fast and slow averaging time constants and alarm threshold for a residual drift monitor. |
| `RelayTestSpec` | Specifies the relay amplitudes and hysteresis for a relay-feedback experiment. |
| `ModeExtractorConfig` | Sets which peaks and valleys the extraction keeps from a measured frequency response. |

These are the ones only this topic's designs take. The rest are under options and specs.
