# Kalman filters and observers

Kalman filters, linear, extended, and unscented, fixed-gain observers, moving-horizon estimation, extended-state and disturbance observers, encoder velocity tracking, and exact differentiation.

Every estimator here ticks the same way. `predict(u)` carries the estimate over one period with the input the plant receives over it, and `update(y)` corrects it with the reading taken at the period's end. `step(y, u)` is both in one call, with u the input applied over the last period. For the lowest latency, split the tick: `update(y)`, then the law on the estimate, then `predict(u)` with the command it just gave, so a reading reaches the command in the tick that took it. Call `predict` every tick and `update` when a reading arrives: a sensor read every few ticks runs on the same filter, which follows its model in between.

Which to use depends on the plant and its readings. A linear plant with readings at a fixed rate: `design::kalman` from a `KalmanNoise` (on a continuous plant, Q a density and R each reading's variance), or `design::observer` from `ObserverPoles` or an `ObserverGain`, run on `FixedGainObserver`, a constant gain. The same Kalman design runs on `KalmanFilter` where the gain cannot be constant: a reading whose noise or C changes, several sensors at their own rates, or an uncertain start. A nonlinear model goes to `ExtendedKalmanFilter`, which linearizes at the estimate, or `UnscentedKalmanFilter`, which needs no Jacobian, both built from your model as a callable. An estimate that must stay inside limits goes to `design::mhe`, which solves a window of readings as a small QP each tick.

The disturbance observers estimate what pushes the plant, so that the command can cancel it. `design::eso` needs no model past the plant's order and its input gain b₀, `design::dob` is the disturbance observer of the literature, Ohnishi's, which inverts a nominal plant through a Q filter (Pₙ⁻¹Q), and `design::innovation_dob` integrates the error of a prediction you form with your own model. Within a Kalman filter, a disturbance model such as `InputDisturbance` estimates the same load as a state.

`design::encoder_tracker` is the encoder PLL, a speed from counts without differentiating them. `design::exact_differentiator` estimates a noisy signal's derivative, such as a speed from a position, with no model but a bound L on its second derivative: Levant's sliding-mode differentiator, exact without noise, and within about √(L·ε) of the derivative under noise bounded by ε. `design::discretize_process_noise` turns a density into the covariance per step that a design on a discrete plant takes.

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
| `encoder_tracker` | Designs an encoder tracker, which gives position and smoothed speed from absolute counts. |
| `exact_differentiator` | Designs Levant's robust exact differentiator, a first-order sliding-mode observer of a signal and its derivative. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `FixedGainObserver` | Runs a state observer with a constant gain: a steady-state Kalman gain, one that places the error poles, or one you give. |
| `KalmanFilter` | Runs the recursive Kalman filter of a linear model, which propagates the estimate and its covariance each tick. |
| `ExtendedKalmanFilter` | Runs an extended Kalman filter, which estimates the state of a nonlinear model by linearizing it at the estimate. |
| `UnscentedKalmanFilter` | Runs an unscented Kalman filter, which estimates the state of a nonlinear model from sigma points, without a Jacobian. |
| `ErrorStateKalmanFilter` | Runs an error-state Kalman filter, which estimates the small error of a state you integrate yourself. |
| `MHE` | Runs a moving-horizon estimator, which fits the states over a window of samples to the readings and holds the estimate inside limits. |
| `ESO` | Runs an extended-state observer, which estimates a plant's output, its derivative and the lumped disturbance on it. |
| `DOB` | Runs a disturbance observer, which estimates the disturbance at the plant's input and subtracts it from your controller's command. |
| `InnovationDOB` | Runs an innovation DOB, which estimates a disturbance from the error of your model's prediction and subtracts it from the command. |
| `EncoderTracker` | Tracks an encoder's position and smoothed speed from absolute counts. |
| `ExactDifferentiator` | Runs an exact differentiator, which estimates a signal's derivative without differencing its noise. |

## Blocks

| Block | What it does |
| --- | --- |
| Observer shape | Names the sizes of a linear filter, as one value: `KalmanFilter<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>`. |
| MHE shape | Names the sizes of a moving-horizon estimator and the parts it holds, as one value: `MHE<MheShape{.nx = 2, .nu = 1, .ny = 1, .nh = 8}, float>`. |

## More functions

| Function | What it does |
| --- | --- |
| `discretize_process_noise` | Converts a process-noise density on a continuous plant to the covariance per step of its sampled model, by Van Loan's method. |

## Options

| Option | What it does |
| --- | --- |
| `InitialCovariance` | Starts the recursive Kalman filter from the error covariance given. |
| `InnovationDeadband` | Makes a disturbance observer ignore an innovation smaller than the threshold. |
| `RecursiveArrival` | Propagates a moving-horizon estimator's arrival weight each tick with a Kalman covariance step, in place of the steady-state P∞⁻¹. |
| `InterpolatePosition` | Makes an encoder tracker's `position()` return the loop's sub-count estimate, in place of the last reading extrapolated by the speed. |

## Specs

| Spec | What it does |
| --- | --- |
| `ESOGains` | Tunes an extended-state observer by its bandwidth ωo and the plant's gain b₀. |
| `DOBSpec` | Sets the Q filter of a disturbance observer, as in `DOBSpec{.q_bandwidth = 200.0}`. |
| `InnovationDOBSpec` | Tunes an innovation DOB in physical units, by its bandwidth and its leak time. |
| `EncoderTrackerSpec` | Sets an encoder tracking loop by its natural frequency, critically damped. |
| `ExactDifferentiatorSpec` | Sets an exact differentiator from a bound L on its signal's second derivative. |

These are the ones only designs of Estimation take. The rest are under options and specs.
