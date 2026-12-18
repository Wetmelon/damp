# Estimation

Kalman filters, fixed-gain observers, moving-horizon estimation, extended-state and disturbance observers, and encoder velocity tracking.

## Designs

| Design | What it does |
| --- | --- |
| `kalman` | Designs a steady-state Kalman filter, which estimates a plant's states from noisy readings with a constant gain. |
| `observer` | Designs a state observer, which estimates a plant's states from its readings with a constant gain. |
| `mhe` | Designs a moving-horizon estimator (MHE), which fits the last NH + 1 states to the readings and holds the estimate inside limits. |
| `eso` | Designs an extended-state observer (ESO), which estimates a plant's output, its derivatives, and the lumped disturbance on it (model error, load, unknown input). |
| `dob` | Designs a first-order disturbance observer (DOB), which estimates a disturbance from the error of your own model's prediction. |
| `classical_dob` | Designs a classical disturbance observer (Ohnishi's DOB, Pₙ⁻¹·Q), which adds to an existing controller an estimate of the disturbance at the plant's input. |
| `encoder_tracker` | Designs an encoder tracker, which gives position and smoothed speed from absolute counts. |
| `state_variable_filter` | Designs a state-variable filter, which gives a signal's filtered value and its first and second derivatives without differentiating it. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `KalmanFilter` | Runs the recursive Kalman filter of a linear model, which propagates the estimate and its covariance each tick. |
| `FixedGainObserver` | Runs a state observer with a constant gain: a steady-state Kalman gain, one that places the error poles, or one you give. |
| `ExtendedKalmanFilter` | Runs an extended Kalman filter, which estimates the state of a nonlinear model by linearizing it at the estimate. |
| `UnscentedKalmanFilter` | Runs an unscented Kalman filter, which estimates the state of a nonlinear model from sigma points, without a Jacobian. |
| `ErrorStateKalmanFilter` | Runs an error-state Kalman filter, which estimates the small error of a state you integrate yourself. |
| `MHE` | Runs a moving-horizon estimator, which fits the states over a window of samples to the readings and holds the estimate inside limits. |
| `ESO` | Runs an extended-state observer, which estimates a plant's output, its derivative and the lumped disturbance on it. |
| `DOB` | Runs a first-order disturbance observer, which estimates a disturbance from the error of your model's prediction and subtracts it from the command. |
| `ClassicalDOB` | Runs a classical disturbance observer, which estimates the disturbance at the plant's input and subtracts it from your controller's command. |
| `EncoderTracker` | Tracks an encoder's position and smoothed speed from absolute counts. |
| `StateVariableFilter` | Runs a state-variable filter on several signals at once, for their filtered values and first two derivatives. |

## More functions

| Function | What it does |
| --- | --- |
| `discretize_process_noise` | Converts a process-noise density on a continuous plant to the covariance per step of its sampled model. |

## Options

| Option | What it does |
| --- | --- |
| `InnovationDeadband` |  |
| `RecursiveArrival` | Propagates a moving-horizon estimator's arrival weight each tick with a Kalman covariance step, in place of the steady-state P∞⁻¹. |
| `InterpolatePosition` |  |

## Specs

| Spec | What it does |
| --- | --- |
| `ESOGains` | Tunes an extended-state observer by its bandwidth ωo and the plant's gain b₀. |
| `DOBSpec` | Tunes a first-order disturbance observer in physical units, by its bandwidth and its leak time. |
| `ClassicalDOBSpec` |  |
| `EncoderTrackerSpec` | Sets an encoder tracking loop by its bandwidth. |
| `StateVariableFilterSpec` | Sets a state-variable filter by the frequency of its triple pole. |

These are the ones only this topic's designs take. The rest are under options and specs.
