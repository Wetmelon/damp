# ErrorStateKalmanFilter

Runs an error-state Kalman filter, which estimates the small error of a state you integrate yourself.

Header <damp/estimation/eskf.hpp>, Category Kalman filters and observers

## Description

You keep the nominal state, such as a quaternion and the sensors' biases, and integrate it. The filter estimates its error δx and the covariance of that error. The error is small, so the linearization stays accurate, and an orientation's error is three numbers without a singularity. Each sample takes these steps:

- Form the transition F of the error at the nominal state, and integrate the nominal state over dt.

- Call `predict` with F and dt: `predict(F, dt)`, or a callable that forms F when the filter runs it.

- For each reading, call `update_innovation` with the innovation y − h(x), the Jacobian H of h with respect to δx, and the reading's covariance R. A reading can have any size.

- Add the error to the nominal state, and call `reset_error_state`.

F, H, and the reset's G are each a dense Matrix, a `PatternMatrix`, whose zeros and ones are known at compile time, or a `ConstMatrix`, whose every entry is. A zero of the last two then costs nothing and a one no multiply, for the same estimate to rounding.

```cpp
ErrorStateKalmanFilter eskf{design::KalmanNoise{.Q = Q}, design::InitialCovariance{.P0 = P0}}; // or eskf{res}, from an ESKFResult
// each sample:
const Matrix<6, 6, float> F = error_transition(x_nom, imu, dt);
x_nom = integrate(x_nom, imu, dt);
eskf.predict(F, dt);
// each reading:
eskf.update_innovation(y - h(x_nom), H, R);
if (eskf.last_status() == UpdateStatus::ok) {
    x_nom = inject(x_nom, eskf.error_state());
    eskf.reset_error_state();
}
```

For an attitude from an IMU, `ESKFOrientationFilter` does all of this, and for a position and a velocity too, `INSNavigator`. Use this class for another error state.

The noise is a `KalmanNoise` with Q alone, as an `ExtendedKalmanFilter`'s: a density on the rate of the error state (through G), and each predict integrates it over its own dt. The noise added therefore follows the time that passed, through a dt that jitters or a missed sample. A covariance per step of a fixed Ts is the density of that over Ts, to first order. The filter runs on the symmetric part of Q. Each reading brings its own R. `set_process_noise(Q)` replaces Q at run time.

A `predict` whose dt is negative or not finite is refused, and so is an update whose innovation is not finite, whose innovation covariance is not positive definite, or whose gate has a threshold that is not finite and positive. The error state and the covariance then stay as they were, and `last_status()` says so.

#### Innovation and gating

`nis()` reads the normalized innovation squared of the last reading, νᵀ S⁻¹ ν with S = H·P·Hᵀ + R, and `log_likelihood()` its Gaussian log-likelihood. An update given an `InnovationGate` after its R, `eskf.update_innovation(nu, H, R, {.max_nis = 11.34F})`, rejects a reading whose NIS passes it: `last_status()` is `rejected`, and nothing changed. The filter keeps no innovation, since you form it. When a correction is not yet injected, ν is what you passed less H·δx.

#### Validity

`valid()` is false for a filter built from a failed design, or with a Q or a P₀ that is not positive semidefinite and finite. None of these compiles when constant-evaluated. At run time the filter then changes nothing, and refuses every update. The covariance is checked where it is set, not after each tick.

## Designs

| Design | What it does |
| --- | --- |
| `eskf_imu` | Designs an attitude filter for an IMU without a magnetometer, which estimates an orientation and the gyroscope's bias with their covariance. |
| `eskf_marg` | Designs an attitude filter for an IMU with a magnetometer, which estimates an orientation and the gyroscope's bias with their covariance. |
| `ins_eskf` | Designs the filter of a strapdown inertial navigator, which estimates position, velocity, orientation, and the IMU's biases. |

## Construction

- `ErrorStateKalmanFilter();`: Constructs a filter with no noise to run on, which is not `valid()` until it is assigned one.

```cpp
constexpr ErrorStateKalmanFilter();
```

- `ErrorStateKalmanFilter(noise, opts...);`: Constructs the filter from its process noise, and the covariance its error starts from.

```cpp
template<typename... Opts>
constexpr ErrorStateKalmanFilter(const design::KalmanNoise<NDX, 0, T>& noise, const Opts&... opts);
```

A density or a covariance that is not positive semidefinite and finite does not compile when constant-evaluated. At run time `valid()` is false and the filter changes nothing.

| Argument | Meaning |
| --- | --- |
| `noise` | The process noise, a `KalmanNoise` with Q alone: a density on the rate of the error state, NDX × NDX, positive semidefinite. |
| `opts` | An `InitialCovariance`, the covariance of the error state, NDX × NDX (left out, the identity). The error state itself starts from 0. |

- `ErrorStateKalmanFilter(other);`: Constructs the same filter in another scalar, with its state, validity, last status, and NIS.

```cpp
template<typename U>
constexpr ErrorStateKalmanFilter(const ErrorStateKalmanFilter<NDX, U>& other);
```

- `ErrorStateKalmanFilter(result);`: Constructs the filter from a design, in any scalar, with its process-noise density and its initial covariance.

```cpp
template<typename U, size_t NY>
constexpr ErrorStateKalmanFilter(const design::ESKFResult<NDX, NY, U>& result);
```

The filter does not take the design's R. Pass it to each update: `update_innovation(innovation, H, res.R)`. A failed design does not compile when constant-evaluated, and the error names its status. At run time `valid()` is false and the filter changes nothing.

| Argument | Meaning |
| --- | --- |
| `result` | The design, such as one from `design::eskf_imu` or `design::ins_eskf`. |

## Object functions

- `predict(propagate_nominal, dt);`: Propagates the error state and its covariance over one step of `dt`.

```cpp
template<typename PredictFn>
    requires ESKFPredictFn<PredictFn, T, NDX>
constexpr void predict(const PredictFn& propagate_nominal, const T dt);
```

Integrate the nominal state yourself. The filter calls `propagate_nominal` once, for the transition F of the error state. A callable that returns F alone has the noise on the rate of the error state (G = I). One that returns an `ErrorStateJacobian` gives the noise input G too.

On a filter that is not `valid()`, and for a `dt` that is negative or not finite, nothing changes, the callable is not called, and `last_status()` is refused.

| Argument | Meaning |
| --- | --- |
| `propagate_nominal` | Callable that takes dt and returns F, or an `ErrorStateJacobian` with F and G. |
| `dt` | Step the noise density is integrated over [s], ≥ 0. |

- `predict(F, dt);`: Propagates the error state and its covariance over one step of `dt`, with the transition F you formed.

```cpp
template<typename FMatrix = Matrix<NDX, NDX, T>>
constexpr void predict(const FMatrix& F, const T dt);
```

It is the callable's form with F given: `eskf.predict(F, dt)`. The noise is on the rate of the error state (G = I). A filter that is not `valid()`, and a `dt` that is negative or not finite, are refused as there.

| Argument | Meaning |
| --- | --- |
| `F` | The transition of the error state over the step, ∂(δx[k+1])/∂(δx[k]), NDX × NDX: a Matrix, a `PatternMatrix`, or a `ConstMatrix`. |
| `dt` | Step the noise density is integrated over [s], ≥ 0. |

- `predict(jacobian, dt);`: Propagates the error state and its covariance over one step of `dt`, with the transition F and the noise input G you formed.

```cpp
constexpr void predict(const ErrorStateJacobian<T, NDX>& jacobian, const T dt);
```

It is the callable's form with F and G given: `eskf.predict({.F = F, .G = G}, dt)`. A filter that is not `valid()`, and a `dt` that is negative or not finite, are refused as there.

| Argument | Meaning |
| --- | --- |
| `jacobian` | The transition F of the error state over the step, and the input G the density enters through, both dense. |
| `dt` | Step the noise density is integrated over [s], ≥ 0. |

- `update_innovation(innovation, H, R);`: Corrects the error state with one reading of any size, given by its innovation.

```cpp
template<size_t NY, typename HMatrix = Matrix<NY, NDX, T>>
constexpr void update_innovation(const ColVec<NY, T>& innovation,
                                 const HMatrix& H,
                                 const Matrix<NY, NY, T>& R);
```

Successive readings can be taken without a `reset_error_state` between them: the correction already made, H·δx, is taken off each innovation. The update is refused, with nothing changed, on a filter that is not `valid()`, for an innovation that is not finite, and when the innovation covariance H·P·Hᵀ + R is not positive definite. `last_status()` says whether it was taken.

| Argument | Meaning |
| --- | --- |
| `innovation` | The reading less its prediction at the nominal state, y − h(x), wrapped where the reading is an angle. |
| `H` | Jacobian of h with respect to the error state, at the nominal state (NY × NDX): a Matrix, a `PatternMatrix`, or a `ConstMatrix`. |
| `R` | Covariance of the reading's noise (NY × NY). |

- `update_innovation(innovation, H, R, gate);`: Corrects the error state with one reading unless its NIS passes the gate's threshold.

```cpp
template<size_t NY, typename HMatrix = Matrix<NY, NDX, T>>
constexpr void update_innovation(const ColVec<NY, T>& innovation,
                                 const HMatrix& H,
                                 const Matrix<NY, NY, T>& R,
                                 const design::InnovationGate<T>& gate);
```

A reading the gate rejects changes nothing, `last_status()` is `rejected`, and `nis()` gives the NIS that failed. Do not inject the error state after one: test for `ok`, as after any update.

| Argument | Meaning |
| --- | --- |
| `innovation` | The reading less its prediction at the nominal state, as the form without a gate takes it. |
| `H` | Jacobian of h with respect to the error state, at the nominal state (NY × NDX): a Matrix, a `PatternMatrix`, or a `ConstMatrix`. |
| `R` | Covariance of the reading's noise (NY × NY). |
| `gate` | The largest NIS taken, a χ² quantile for NY degrees of freedom: `{.max_nis = 11.34F}` rejects 1 % of good readings of 3 entries. |

- `error_state();`: Returns the estimate of the error state, which is zero after `reset_error_state`.

```cpp
constexpr const ColVec<NDX, T>& error_state() const;
```

- `set_error_state(dx_new);`: Overwrites the error state, before you add it to the nominal state.

```cpp
constexpr bool set_error_state(const ColVec<NDX, T>& dx_new);
```

Use it to limit an orientation correction, so that a bad reading cannot turn the quaternion far, or to hold a bias that has reached its limit.

| Argument | Meaning |
| --- | --- |
| `dx_new` | The error state. |

Returns: True when it is in force. False, with nothing changed, for an entry that is not finite.

- `reset_error_state(G);`: Sets the error state to zero, after you have added it to the nominal state.

```cpp
template<typename GMatrix = Matrix<NDX, NDX, T>>
constexpr void reset_error_state(const GMatrix& G = GMatrix::identity());
```

The covariance becomes G·P·Gᵀ. For an orientation error δθ in the body frame, the attitude block of the exact G is I − ½[δθ]×, close to the identity for a small correction (Solà, 2017, §6.3).

| Argument | Meaning |
| --- | --- |
| `G` | Jacobian of the reset, NDX × NDX (the identity by default): a Matrix, a `PatternMatrix`, or a `ConstMatrix`. |

- `reset();`: Forgets the last status and the last reading's NIS. The error state and its covariance stay.

```cpp
constexpr void reset();
```

Unlike the other filters' `reset()`, it does not return to the start. An error-state filter's reset is the one after an injection (Solà, 2017, §6.3), `reset_error_state()`, which sets δx to 0 and carries P as G·P·Gᵀ. A bare `reset()` that put P back to P₀ would discard the covariance where that one was meant. `reset(dx0, P0)` restarts the filter.

- `reset(dx0, P0);`: Replaces the error state and its covariance, and forgets the last status and the last reading's NIS.

```cpp
constexpr bool reset(const ColVec<NDX, T>& dx0, const Matrix<NDX, NDX, T>& P0);
```

Use it to restart the filter, or after a propagation done outside it. The noise density stays. A filter that was not `valid()` for the P0 it was built with is valid after it.

| Argument | Meaning |
| --- | --- |
| `dx0` | The error state. |
| `P0` | Its covariance. |

Returns: True when the filter restarted. False, with nothing changed, for a dx0 with an entry that is not finite, and for a P0 that is not symmetric, positive semidefinite, and finite.

- `covariance();`: Returns the covariance of the error state.

```cpp
constexpr const Matrix<NDX, NDX, T>& covariance() const;
```

- `process_noise();`: Returns the process noise Q, a density on the rate of the error state: the symmetric part of the one given.

```cpp
constexpr const Matrix<NDX, NDX, T>& process_noise() const;
```

- `set_process_noise(Q);`: Replaces the process noise, for an adaptive Q or tuning on the device.

```cpp
constexpr bool set_process_noise(const Matrix<NDX, NDX, T>& Q);
```

The filter runs on the symmetric part of Q, as its constructor does. The error state, the covariance, and `valid()` are kept.

| Argument | Meaning |
| --- | --- |
| `Q` | The noise as the constructor takes it, a density on the rate of the error state, NDX × NDX, positive semidefinite. |

Returns: True when it is in force. False, with nothing changed, for a Q that is not positive semidefinite and finite.

- `last_status();`: Returns whether the last update took its reading (`ok`), refused it (`refused`), or its gate rejected it (`rejected`).

```cpp
constexpr UpdateStatus last_status() const;
```

A `predict` that is refused sets `refused` too, until the next update.

- `nis();`: Returns the normalized innovation squared νᵀ·S⁻¹·ν of the last reading taken or rejected, S = H·P·Hᵀ + R: 0 before any.

```cpp
constexpr T nis() const;
```

- `log_likelihood();`: Returns the Gaussian log-likelihood of the last reading taken or rejected, −½(NIS + log det S + NY·log 2π): 0 before any.

```cpp
constexpr T log_likelihood() const;
```

- `valid();`: Returns true when the filter runs: its design succeeded, and its noise density and its last initial covariance are positive semidefinite.

```cpp
constexpr bool valid() const;
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `NDX` | Size of the error state: 6 for an orientation and a gyroscope bias, 15 for an inertial navigator. |
| `T` | Scalar type (default: float). |

## Algorithm

Predict integrates the density by the trapezoidal rule, half before the transition and half after:

$$
\delta x \leftarrow F\,\delta x, \qquad
   P \leftarrow F\,\bigl(P + \tfrac{\Delta t}{2} G Q_c G^\top\bigr)\,F^\top + \tfrac{\Delta t}{2} G Q_c G^\top ,
$$

a sum of positive semidefinite terms. The rule is exact on the leading term, $Q_c \Delta t$, and carries the couplings F makes (a bias's walk into the attitude, an accelerometer's noise into position) to second order in $\Delta t$. An update with the innovation $\nu$ is in the Joseph form:

$$
K = P H^\top (H P H^\top + R)^{-1}, \qquad
   \delta x \leftarrow \delta x + K(\nu - H\,\delta x), \qquad
   P \leftarrow (I - K H) P (I - K H)^\top + K R K^\top .
$$

## References

- "Quaternion kinematics for the error-state Kalman filter" (Solà, 2017), §5–6
