# Kalman filters and observers

Estimate a plant's states and the load on it from noisy readings: Kalman filters for linear and nonlinear plants, observers, moving-horizon estimation, disturbance observers, and speed from an encoder.

## Overview

Every estimator here ticks the same way. `predict(u)` carries the estimate over one period with the input the plant receives over it, and `update(y)` corrects it with the reading taken at the period's end. `step(y, u)` is both in one call, with u the input applied over the last period.

For the lowest latency, split the tick: `update(y)`, then the law on the estimate, then `predict(u)` with the command it just gave, so a reading reaches the command in the tick that took it. Call `predict` every tick and `update` when a reading arrives: a sensor read every few ticks runs on the same filter, which follows its model in between.

Which to use depends on the plant and its readings:

| What you have | What to use |
| --- | --- |
| A linear plant, readings at a fixed rate, and their noise | `design::kalman`, run as a `FixedGainObserver`: a constant gain |
| The same plant, with error poles to place or a gain you have | `design::observer` with `ObserverPoles` or an `ObserverGain` |
| A reading whose noise or C changes, sensors at their own rates, or an uncertain start | The same Kalman design, run as a `KalmanFilter`, which propagates the covariance each tick |
| A linear plant whose A changes at run time | `KalmanFilter`, with each period's transition: `predict(u, Phi)` |
| A nonlinear plant near one operating point | `design::kalman` on its `design::linearize` |
| A nonlinear plant far from any one point | `ExtendedKalmanFilter`, which linearizes at the estimate, or `UnscentedKalmanFilter`, which needs no Jacobian, on your model as a callable |
| The same filter, and a reading that arrives late, such as a camera's | `LateReadings`, which applies it at the time it was taken |
| A state you integrate yourself, such as a quaternion, and its small error to estimate | `ErrorStateKalmanFilter`. For an attitude or a position from an IMU, the filters of Attitude and navigation already do it |
| An estimate that must stay inside limits, such as a level ≥ 0 | `design::mhe`, which solves a window of readings as a small QP each tick |
| Counts from an encoder, and a speed to find | `design::encoder_tracker`, the encoder PLL, which does not differentiate the counts |
| A noisy signal without a model, and its derivative to find | `design::exact_differentiator`, from a bound L on the second derivative |

Where a filter starts is an option on every one of them, `InitialEstimate{x0}` and `InitialCovariance{.P0 = P0}`: of the design, or of the constructor of a filter built from its model, such as an `ExtendedKalmanFilter`. On `design::mhe` the covariance goes with a `RecursiveArrival`. `reset()` returns there.

A disturbance observer estimates what pushes the plant, so that the command can cancel it:

| What you have | What to use |
| --- | --- |
| A Kalman filter, or a law with one | A disturbance model among its options, such as `InputDisturbance`, which estimates the load as a state |
| The plant's order and its input gain b₀ alone | `design::eso`, an extended state observer |
| A nominal model of the plant | `design::dob`, Ohnishi's disturbance observer, which inverts the model through a Q filter (Pₙ⁻¹Q) |
| A prediction you form with your own model | `design::innovation_dob`, which integrates that prediction's error |

`design::exact_differentiator` is Levant's sliding-mode differentiator: exact without noise, and within about √(L·ε) of the derivative under noise bounded by ε. `design::kalman` takes, on a continuous plant, Q as a density and R as each reading's variance.

## Example

```cpp
// A motor's shaft read by an encoder: x = [angle, speed], u = current, y = angle
// J ω̇ = Kt i − b ω, with Kt/J = 250 rad/s² per A and b/J = 0.5 /s
constexpr double     kTs = 1e-3; // [s]: the tick, with a reading on each
constexpr StateSpace kMotor{.A = Matrix{{0.0, 1.0}, {0.0, -0.5}}, .B = Matrix{{0.0}, {250.0}}, .C = Matrix{{1.0, 0.0}}};

// The noise, from what you know of the hardware:
// Q, a density in continuous time: the load's jitter on ω̇, 50 (rad/s²)²·s, none on the angle.
//   The design integrates it over the period: never multiply it by kTs.
// R, each reading's variance: a 4096-count encoder's quantization, q²/12 with q one count in rad.
constexpr double              kCount = 2.0 * numbers::pi_v<double> / 4096.0;
constexpr design::KalmanNoise kNoise{.Q = diag(0.0, 50.0), .R = kCount * kCount / 12.0};

// The design: the plant sampled at kTs, its noise per step, and the gain of the filter's Riccati equation
constexpr auto kRes = design::kalman(kMotor, kTs, kNoise);

// On the target, in float: the observer with its model and gain constants of the type
constinit Law<kRes, float> observer;

// Each tick: correct with the reading taken now, use the estimate, then predict with the command
float speed_loop(float angle_read, float speed_ref) {
    observer.update(ColVec{angle_read});
    const float speed = observer.state()[1];          // [rad/s], with no derivative of the counts
    const float current = 0.2F * (speed_ref - speed); // [A], a proportional speed loop
    observer.predict(ColVec{current});                // the current held over the coming period
    return current;
}
```

## Designs

| Design | What it does |
| --- | --- |
| `kalman` | Designs a steady-state Kalman filter, which estimates a plant's states from noisy readings with a constant gain. |
| `observer` | Designs a state observer, which estimates a plant's states from its readings with a constant gain. |
| `mhe` | Designs a moving-horizon estimator (MHE), which fits the last NH + 1 states to the readings and holds the estimate inside limits. |
| `eso` | Designs an extended-state observer (ESO), which estimates a plant's output, its derivatives, and the lumped disturbance on it (model error, load, unknown input). |
| `dob` | Designs a disturbance observer (DOB, Ohnishi's Pₙ⁻¹·Q), which adds to an existing controller an estimate of the disturbance at the plant's input. |
| `innovation_dob` | Designs an innovation disturbance observer, which estimates a disturbance from the error of a prediction you form with your own model, linear or not. |
| `encoder_tracker` | Designs an encoder tracker, which gives position and smoothed velocity from absolute counts. |
| `exact_differentiator` | Designs Levant's robust exact differentiator, a first-order sliding-mode observer of a signal and its derivative. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `FixedGainObserver` | Runs a state observer with a constant gain: a steady-state Kalman gain, one that places the error poles, or one you give. |
| `KalmanFilter` | Runs the recursive Kalman filter of a linear model, which propagates the estimate and its covariance each tick. |
| `ExtendedKalmanFilter` | Runs an extended Kalman filter, which estimates the state of a nonlinear model by linearizing it at the estimate. |
| `UnscentedKalmanFilter` | Runs an unscented Kalman filter, which estimates the state of a nonlinear model from sigma points, without a Jacobian. |
| `LateReadings` | Runs an `ExtendedKalmanFilter` or an `UnscentedKalmanFilter` whose readings may arrive late, each applied at the time it was taken. |
| `ErrorStateKalmanFilter` | Runs an error-state Kalman filter, which estimates the small error of a state you integrate yourself. |
| `MHE` | Runs a moving-horizon estimator, which fits the states over a window of samples to the readings and holds the estimate inside limits. |
| `ESO` | Runs an extended-state observer, which estimates a plant's output, its derivative and the lumped disturbance on it. |
| `DOB` | Runs a disturbance observer, which estimates the disturbance at the plant's input and subtracts it from your controller's command. |
| `InnovationDOB` | Runs an innovation DOB, which estimates a disturbance from the error of your model's prediction and subtracts it from the command. |
| `EncoderTracker` | Tracks an encoder's position and smoothed velocity from absolute counts. |
| `ExactDifferentiator` | Runs an exact differentiator, which estimates a signal's derivative without differencing its noise. |

## C++ types

| Page | What it does |
| --- | --- |
| MHE shape | Gives the sizes of a moving-horizon estimator in its C++ type, for the rare place where you write the type out yourself: `MHE<MHEShape{.nx = 2, .nu = 1, .ny = 1, .nh = 8}, float>`. |
| Observer shape | Gives the sizes of a Kalman filter or an observer in its C++ type, for the rare place where you write the type out yourself: `KalmanFilter<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>`. |

## Options

| Option | What it does |
| --- | --- |
| `KalmanNoise` | Gives an estimator's process-noise covariance Q (a density on a continuous plant) and each reading's noise covariance R, always a variance and never scaled by Ts. |
| `ObserverPoles` | Places a filter's error poles, as a Luenberger observer's, in place of a `KalmanNoise`'s Kalman gain. |
| `ObserverJordanPoles` | Places a filter's error poles with a chosen Jordan structure, and spends the freedom of several readings on a chosen objective. |
| `ObserverGain` | Gives a filter's innovation gain M directly, in place of a noise or poles. |
| `InitialEstimate` | Starts a recursive estimator from the estimate given, one entry per state or parameter. |
| `InitialCovariance` | Starts a recursive Kalman filter, or a moving-horizon estimator, from the error covariance given. |
| `SigmaPoints` | Sets where an `UnscentedKalmanFilter`'s sigma points lie, and how they are weighted. |
| `InnovationGate` | Rejects a reading whose normalized innovation squared, νᵀ S⁻¹ ν with S = C P Cᵀ + R, passes a threshold. |
| `InnovationDeadband` | Makes a disturbance observer ignore an innovation smaller than the threshold. |
| `RecursiveArrival` | Propagates a moving-horizon estimator's arrival weight each tick with a Kalman covariance step, in place of the steady-state P∞⁻¹. |
| `InterpolatePosition` | Makes an encoder tracker's `position()` return the loop's sub-count estimate, in place of the last reading extrapolated by the velocity. |

## Specs

| Spec | What it does |
| --- | --- |
| `ESOSpec` | Tunes an extended-state observer by its bandwidth ωo and the plant's gain b₀. |
| `DOBSpec` | Sets the Q filter of a disturbance observer, as in `DOBSpec{.bandwidth = 200.0}`. |
| `InnovationDOBSpec` | Tunes an innovation DOB in physical units, by its bandwidth and its leak time. |
| `EncoderTrackerSpec` | Sets an encoder tracking loop by its bandwidth, critically damped. |
| `ExactDifferentiatorSpec` | Sets an exact differentiator from a bound L on its signal's second derivative. |

Its designs take others too, which several topics share: they are under options and specs.
