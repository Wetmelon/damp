# KalmanNoise

Gives an estimator's process-noise covariance Q (a density on a continuous plant) and each reading's noise covariance R, always a variance and never scaled by Ts.

Header <damp/estimation/kalman_filter.hpp>, Kind design::kind::KalmanNoise, Category Kalman filters and observers

## Description

`Q` and `R` are the covariances of Kalman's model, not the signals. The plant is ẋ = Ax + Bu + Gw, or $x[k+1] = A x[k] + B u[k] + G w[k]$ on a discrete plant, read as y = Cx + Du + Hv. `Q` is the covariance of w, and `R` that of v.

`design::kalman`, `design::observer`, and `design::mhe` take the noise as the argument after the plant (and Ts): `design::kalman(plant, kTs, KalmanNoise{.Q = Qc, .R = 0.01})`. `design::state_feedback` and `design::mpc` take it among their trailing options, where it selects a law that runs on a Kalman filter. The noise deduces its sizes from its fields: a matrix gives its own size, and a scalar is 1 × 1, so `KalmanNoise{.Q = diag(1e-6, 1e-2), .R = 0.01}` is a `KalmanNoise<2, 1>`. The design converts its scalar to the plant's. A noise not sized to the plant does not compile.

```cpp
// A double integrator read by its position: x = [position, speed]
constexpr double     kTs = 0.01;
constexpr StateSpace plant{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
// Q: a density, none on the position and 0.5 (m/s²)²·s on the speed; R: 1 mm RMS, a variance [m²]
constexpr auto kKf = design::kalman(plant, kTs, design::KalmanNoise{.Q = diag(0.0, 0.5), .R = 1e-6});
// The same R from a datasheet: 30 µm/√Hz behind a filter whose noise bandwidth is 1 kHz
constexpr double kR = reading_variance(30e-6, 1000.0); // 9·10⁻⁷ m², about 1 mm RMS
```

On a continuous plant (the `kalman(sys, Ts, noise)` form) `Q` and `R` are not the same kind of number: `Q` is a density and `R` is a variance. This is the continuous-discrete Kalman filter, also called the sampled-data or hybrid filter, the model of a continuous process read at instants:

$$
\dot x = A x + B u + G w, \quad E[w(t)\,w(\tau)^\top] = Q\,\delta(t - \tau), \qquad
   y_k = C x(t_k) + D u_k + H v_k, \quad E[v_k v_k^\top] = R .
$$

Each field is the kind its noise has:

- `Q` is a density because the plant integrates w between readings. White noise has no value at an instant, only an integral: over t seconds the integral of w has covariance Q·t. So `Q` is in (units of w)²·s, the same as per Hz. The design integrates it over one period through the dynamics (Van Loan), so the same `Q` gives the same filter at any rate. Do not multiply it by Ts. From a one-sided amplitude density N in units/√Hz, Q = N²/2.

- `R` is a variance because a reading is one number taken at an instant, after its noise has passed the sensor's own filter. (White noise sampled at an instant would have an infinite variance.) It is in (units of y)², and a property of the sensor as configured, not of the tick: a reading that scatters by 10 mV RMS has R = 1e-4 V² at 1 kHz and at 10 kHz. `R` is therefore the same on either plant, and the design never scales it by Ts. Its diagonal holds each reading's variance, and its off-diagonal entries the cross-covariances between readings, usually 0. Log the sensor at rest and take the variance, or give its datasheet's density and its filter's noise bandwidth to `reading_variance`.

`R` is the raw reading's variance: what the ADC gives, with any analog filter ahead of it already in the number. Give the estimator that reading, not the output of a filter that the firmware runs. Such a filter adds lag that the estimator's model does not have, and with its states in the model the best estimate is the raw reading's: it undoes the filter. An analog filter's lag goes in the plant, `series(plant, filter)`, with no noise on the filter's states and the same `R`.

On a discrete plant both are covariances per sample: `Q` is the covariance added per step, and `R` is as above. The meaning of `Q` follows the plant's time domain, as that of `LQRCost` does.

Both fields are required, and braces that leave one out do not compile. No value could stand for it: Q = 0 is a model with no error, and R = 0 a perfect reading. The exception is a field with no entries, such as an `ExtendedKalmanFilter`'s `R`.

With a disturbance model (a filter on [x; d]), the random walk of d is the model's own `walk` (`InputDisturbance{.walk = q}`), not the noise's. The same `KalmanNoise` passes to a design with a disturbance model or without one.

Both matrices are symmetric and positive semidefinite, else the design refuses them (`DesignStatus::bad_weights`). A singular `R` is a reading, or a combination of readings, with no noise of its own. It is accepted as long as the innovation covariance S = CPCᵀ + HRHᵀ, which the gain inverts, is not singular, and refused when it is (`DesignStatus::singular`).

#### Checking the noise

No design can tell a density from a variance, and the result does not show a mistake. A wrong kind is a factor of Ts in Q/R, 1000 at 1 kHz. The filter's bandwidth moves with a root of Q/R, the fourth root on a double integrator, so the filter comes out a few times faster or slower, which is still a plausible filter. Check the noise against the sensor instead:

- At rest, the variance of a log of the readings is the diagonal of `R`.

- Running, the innovations y − ŷ of a filter with the right noise are white, with the covariance S = CPCᵀ + HRHᵀ of its design. `innovation()` reads the last one on `FixedGainObserver` and `KalmanFilter`; the MHE has none. A variance well above S says `Q` or `R` was given too small, and one well below S too large.

#### Why neither field takes the other's kind

Neither field can take the other's kind without a model the design does not have:

- A density for `R` becomes a variance only through the sensor's noise bandwidth, which the design cannot see. MATLAB®'s kalmd takes a density and uses R/Ts, the variance of a reading averaged over exactly one period (an integrate-and-dump sampler). A sensor with a filter or an output rate of its own keeps its variance when Ts changes, and R/Ts would move it. An encoder's quantization, q²/12, has no density at all. If your reading is such an average, give `reading_variance(asd, 1 / (2 * kTs))`. `matlab::kalmd` keeps MATLAB®'s convention.

- A covariance per step for `Q` on a continuous plant would have to be redone at each rate, and has the wrong shape. The dynamics correlate the states within the period, so what w adds to the state is a full NX × NX covariance, not an NW × NW one on the inputs of G. A double integrator's position takes Ts³/3 of the velocity's noise, for example. Q·Ts is only the first-order term.

To give both per sample, use the discrete form, on a model that is per step already. The continuous form also integrates a delay and a disturbance's walk into the period's noise.

Note

Compare with MATLAB®'s kalmd(sys, Qn, Rn, Ts), which takes both as densities and passes Rn/Ts as the reading's variance. `matlab::kalmd` keeps that convention.

## Fields

```cpp
design::KalmanNoise{.Q = …, .R = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.Q` | `Matrix<NW, NW, T>` | The covariance of the process noise w on the inputs of G, NW × NW, positive semidefinite (required). On a continuous plant it is a density in (units of w)²·s, which the design integrates over Ts: never multiply it by Ts (from a one-sided density N in units/√Hz, it is N²/2). On a discrete plant it is the covariance added per step. |
| `.R` | `Matrix<NV, NV, T>` | The covariance of the measurement noise v at each sample, NV × NV, positive semidefinite (required unless it has no entries). The diagonal holds each reading's variance σ² in (units of y)², not a density and never divided by Ts. The entries off it are the cross-covariances between readings, usually 0. It is the same on a continuous and a discrete plant. |

## Designs

- `design::kalman` its `noise` argument

- `design::mhe` its `noise` argument

- `design::mpc`

The law runs on a steady-state Kalman filter's estimate of the state, as `design::kalman` designs it with the same options, and takes the outputs, `update(y)`. With a disturbance model the filter estimates `d` too.

- `design::observer` its `spec` argument

- `design::parameter_estimator` its `noise` argument

- `design::state_feedback`

Runs the law on a steady-state Kalman filter's estimate of the state, as `design::kalman` designs it. The law is an LQG, or an LQGI with an `IntegralAction`. The noise is sized to the plant: `Q` has a row and a column per state, or per column of `G` when the plant names one, and `R` per reading, or per column of `H`. Another size does not compile.

## References

- "Stochastic Processes and Filtering Theory" (Jazwinski, 1970), ch. 7 (the continuous-discrete filter)
- "Optimal State Estimation" (Simon, 2006), §8.1 (continuous and discrete white noise)
