# KalmanFilter

Runs the recursive Kalman filter of a linear model, which propagates the estimate and its covariance each tick.

Header <damp/estimation/kalman_filter.hpp>, Category Estimation

## Description

Use it where the gain cannot be constant: a reading whose noise or geometry changes, several sensors at different rates, or a start from an uncertain estimate. Where the readings arrive every period with a constant noise, run the same design on `FixedGainObserver`. Its gain is constant, and at 10 states and 6 outputs it takes about 6 % of this filter's multiply-accumulates per tick, with no square root.

Call `predict(u)` once per period with the input the plant receives over it, and an update for each reading:

```cpp
constexpr double kTs = 0.01;
constexpr auto kRes = design::kalman(plant, kTs, design::KalmanNoise{.Q = Qc, .R = sigma2});
static constinit KalmanFilter kf{kRes.as<float>()}; // a failed design does not compile
// each tick:
kf.update(y);               // the model's own reading, with its C, D and R
kf.update(theta, C_enc, r); // a second sensor, y = C·x + v, when it has a reading
u = law.step(kf.state());
kf.predict(u);              // to the next sample
```

`step(y, u)` is both in one call: predict with the input applied over the last period, then update. Without a design, build the filter from a discrete model and its noise: `KalmanFilter kf{sys, {.Q = Q, .R = R}, x0, P0}`.

An update is refused, with the estimate and the covariance unchanged, for a reading that is not finite, an R that is not positive semidefinite, or an innovation covariance C·P·Cᵀ + R that is singular. `last_status()` says whether the last reading was taken.

The initial covariance, Q, and R may be singular: a state known exactly, or a noise input with no variance. A reading with no noise of its own is a perfect measurement, and the estimate then agrees with it to rounding. It is refused only where the state it reads is already known exactly.

`valid()` is false for a filter from a failed design, or from a model whose Ts is not finite and positive or whose P₀, Q, or R is not positive semidefinite and finite. None of these compiles when constant-evaluated. At run time `predict` then changes nothing, and every update is refused. A `reset(x0, P0)` with a good P₀ makes the filter valid again, unless its model or its noise is what failed.

#### Disturbance model and delays

A design with a disturbance model runs as one filter on the plant's states and the disturbance's, d last. `state_estimate()` reads the plant's states and `disturbance_estimate()` d. A design with an `InputDelay` or an `OutputDelay` holds the delay states among its states, after the plant's. An input's delay states are known exactly, so their covariance is zero.

#### Operating point

On a design about an operating point (a linearization as the plant, or an `OperatingPoint` option) the filter takes and reports absolute values: inputs, readings, estimates, `set_state(x)`, and `reset(x0, P0)`. Inside it works in deviations from the point, which keep their precision in float far from zero. `set_operating_point(op)` moves the point and keeps the estimate.

#### Constant model

On a `constexpr` design, `Law<kRes, float>::Recursive` is this filter with the model and the noise as constants of the type. They take no RAM, and the products with A and C have no term for an exact zero. It is default-constructed only, at an estimate of 0 with the design's steady-state covariance. An update with another C runs dense.

## Designs

| Design | What it does |
| --- | --- |
| `kalman` | Designs a steady-state Kalman filter, which estimates a plant's states from noisy readings with a constant gain. |
| `observer` | Designs a state observer, which estimates a plant's states from its readings with a constant gain. |

## Construction

- `KalmanFilter();`: Constructs a filter with no design, which is not `valid()` until it is assigned one; `Law<kRes, T>::Recursive` is valid.

```cpp
constexpr KalmanFilter();
```

- `KalmanFilter(result);`: Constructs the filter from its design, in any scalar, at an estimate of 0 with the design's steady-state covariance.

```cpp
template<typename U, size_t NDR, auto OP>
    requires(!Store::constant && (ND == 0 || NDR == ND))
constexpr KalmanFilter(const design::KalmanResult<NX, NU, NY, U, NW, NV, NDR, OP>& result);
```

The estimate of a design about an operating point starts at the point. The design's Q and R are the noise. A design with a disturbance model gives a filter of its ND disturbance states, or, on a filter declared with ND = 0, states like any other. A failed design does not compile when constant-evaluated, and the error names its status. At run time `valid()` is false and the filter changes nothing.

| Argument | Meaning |
| --- | --- |
| `result` | The design, from `design::kalman` or `design::observer` with a `KalmanNoise`. |

- `KalmanFilter(model, noise, x0, P0);`: Constructs the filter from a discrete model and its noise, `KalmanFilter kf{sys, {.Q = Q, .R = R}}`.

```cpp
constexpr KalmanFilter(const StateSpace<NX, NU, NY, T, NW, NV>& model,
                       const design::KalmanNoise<NW, NV, T>& noise,
                       const ColVec<NX, T>& x0 = ColVec<NX, T>{},
                       const Matrix<NX, NX, T>& P0 = Matrix<NX, NX, T>::identity());
```

The model's own reading, which `update(y)` takes, has the covariance H·R·Hᵀ. A continuous model, or a noise or a covariance that is not positive semidefinite and finite, does not compile when constant-evaluated. At run time `valid()` is false and the filter changes nothing.

| Argument | Meaning |
| --- | --- |
| `model` | The discrete model (Ts > 0). |
| `noise` | The noise: Q the covariance added per step on the inputs of G, R the covariance of each reading on the inputs of H. |
| `x0` | Initial estimate (default: 0). |
| `P0` | Initial covariance, positive semidefinite (default: the identity). |

- `KalmanFilter(model, noise, x0, P0);`: Constructs the filter from a discrete model that names no noise inputs.

```cpp
template<size_t NWP, size_t NVP>
    requires(!Store::constant && (NWP != NW || NVP != NV) && detail::noise_inputs<NX, NWP> == NW && detail::noise_inputs<NY, NVP> == NV)
constexpr KalmanFilter(const StateSpace<NX, NU, NY, T, NWP, NVP>& model,
                       const design::KalmanNoise<NW, NV, T>& noise,
                       const ColVec<NX, T>& x0 = ColVec<NX, T>{},
                       const Matrix<NX, NX, T>& P0 = Matrix<NX, NX, T>::identity());
```

A model with no G has noise on every state (G = I, Q is NX × NX), and one with no H on every reading (H = I, R is NY × NY), as `design::kalman` reads it. The arguments are otherwise those of the form above.

| Argument | Meaning |
| --- | --- |
| `model` | The discrete model (Ts > 0). |
| `noise` | The noise: Q the covariance added per step, R the covariance of each reading. |
| `x0` | Initial estimate (default: 0). |
| `P0` | Initial covariance, positive semidefinite (default: the identity). |

- `KalmanFilter(other);`: Constructs the same filter in another scalar, with its estimate and covariance.

```cpp
template<typename U>
    requires(!Store::constant)
constexpr KalmanFilter(const KalmanFilter<NX, NU, NY, U, NW, NV, ND, detail::HeldKalman<NX, NU, NY, U, NW, NV, Store::about>>& other);
```

## Object functions

- `predict(u);`: Propagates the estimate and the covariance over one period with the input `u`.

```cpp
constexpr void predict(const ColVec<NU, T>& u);
```

`u` is the input the plant receives over the period. The updates' feedthrough D·u takes it until the next predict. A filter that is not `valid()` changes nothing.

The input is not tested: one that is not finite makes the estimate not finite, and every reading after it is refused until a `reset(x0, P0)`. Check it first, with `damp::isfinite`, where it can be.

- `update(y);`: Corrects the estimate with the model's own reading, whose C, D, and noise are the model's.

```cpp
constexpr void update(const ColVec<NY, T>& y);
```

`innovation()` then gives the innovation of this reading. A refused reading changes nothing, and `last_status()` says so.

| Argument | Meaning |
| --- | --- |
| `y` | The reading. |

- `update(y, C, R);`: Corrects the estimate with a reading of any size, y = C·x + v, such as a second sensor's.

```cpp
template<size_t NY2>
constexpr void update(const ColVec<NY2, T>& y,
                      const Matrix<NY2, NX, T>& C,
                      const Matrix<NY2, NY2, T>& R);
```

Use it too for a reading whose noise or geometry changes, or for a part of the model's outputs. A refused reading changes nothing, and `last_status()` says so.

| Argument | Meaning |
| --- | --- |
| `y` | The reading, NY2 entries. |
| `C` | Output matrix of the reading on the filter's states (NY2 × NX). |
| `R` | Covariance of the reading's noise, positive semidefinite. A row with no variance is a perfect measurement. |

- `update(y, C, D, R);`: Corrects the estimate with a reading of any size that has a feedthrough, y = C·x + D·u + v.

```cpp
template<size_t NY2>
constexpr void update(const ColVec<NY2, T>& y,
                      const Matrix<NY2, NX, T>& C,
                      const Matrix<NY2, NU, T>& D,
                      const Matrix<NY2, NY2, T>& R);
```

u is the input of the last `predict`. A refused reading changes nothing, and `last_status()` says so.

| Argument | Meaning |
| --- | --- |
| `y` | The reading, NY2 entries. |
| `C` | Output matrix of the reading on the filter's states (NY2 × NX). |
| `D` | Feedthrough of the input (NY2 × NU). |
| `R` | Covariance of the reading's noise, positive semidefinite. A row with no variance is a perfect measurement. |

- `update(y, C, R);`: Corrects the estimate with a reading y = C·x + v whose C has zeros and ones known at compile time.

```cpp
template<auto& Pattern, size_t NY2>
constexpr void update(const ColVec<NY2, T>& y,
                      const PatternMatrix<Pattern, T>& C,
                      const Matrix<NY2, NY2, T>& R);
```

It is the form with a dense C, with no term for a zero and no multiply for a one.

| Argument | Meaning |
| --- | --- |
| `y` | The reading, one entry per row of C. |
| `C` | Output matrix of the reading on the filter's states, on its sparsity pattern. |
| `R` | Covariance of the reading's noise, positive semidefinite. A row with no variance is a perfect measurement. |

- `update(y, C, D, R);`: Corrects the estimate with a reading y = C·x + D·u + v whose C has zeros and ones known at compile time.

```cpp
template<auto& Pattern, size_t NY2>
constexpr void update(const ColVec<NY2, T>& y,
                      const PatternMatrix<Pattern, T>& C,
                      const Matrix<NY2, NU, T>& D,
                      const Matrix<NY2, NY2, T>& R);
```

- `step(y, u);`: Runs one tick: predicts with the last input, then corrects with the model's own reading.

```cpp
constexpr Estimate step(const ColVec<NY, T>& y, const ColVec<NU, T>& u);
```

When the reading is refused the prediction stands, and `last_status()` says so. A filter that is not `valid()` returns the estimate as it was.

| Argument | Meaning |
| --- | --- |
| `y` | The reading taken now. |
| `u` | The input applied over the period before it. |

Returns: The estimate, as `state()` gives it.

- `state();`: Returns the estimate of the filter's states, the ND disturbance states last.

```cpp
constexpr Estimate state() const;
```

It is absolute about an operating point, and is then formed on the call and returned by value. Otherwise it is returned by reference.

- `at_command();`: Returns the estimate as the filter stores it, a deviation from the operating point about one.

```cpp
constexpr const ColVec<NX, T>& at_command() const;
```

It is for a law that runs on the deviation. Read `state()` or `state_estimate()` instead, which are absolute.

- `state_estimate();`: Returns the estimate of the model's states, without the ND disturbance states, absolute about an operating point.

```cpp
constexpr ColVec<NXE, T> state_estimate() const;
```

- `operating_point();`: Returns the operating point the filter runs about: the plant's states, inputs, and outputs there.

```cpp
constexpr design::OperatingPoint<NXP, NUP, NY, T> operating_point() const;
```

It is the point the design took, or the last `set_operating_point`. It has the plant's sizes, without the delay states that the filter's model adds.

- `set_operating_point(op);`: Moves the operating point of the filter's model, with the estimate and its covariance kept.

```cpp
template<size_t GX, size_t GU, size_t GY, typename U>
    requires(Store::point && !Store::constant)
constexpr bool set_operating_point(const design::OperatingPoint<GX, GU, GY, U>& op);
```

The readings and the inputs from then on are about the new point. It is the plant's point, as `design::linearize` and `design::trim` hold it: the filter places it on its own model, u in each input delay state and y in each late reading's. `.x` or `.u` left out is 0. The filter reads `.y`, so a point without it does not compile, and neither does a `.x` or a `.u` of another size than the plant's.

The function is absent on a design without a point, and on `Law<kRes, T>::Recursive`, whose point is a constant of the type.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `op` | The new point, in any scalar. |

Returns: True when it is in force. False, with nothing changed, for an entry that is not finite.

- `disturbance_estimate();`: Returns the estimate of the disturbance, the last ND states, with no entries when ND = 0.

```cpp
constexpr ColVec<ND, T> disturbance_estimate() const;
```

- `last_status();`: Returns whether the last update took its reading (`ok`) or refused it (`refused`), with the estimate and the covariance unchanged.

```cpp
constexpr UpdateStatus last_status() const;
```

- `innovation();`: Returns the innovation y − C·x̂ − D·u of the last `update(y)` that was taken.

```cpp
constexpr const ColVec<NY, T>& innovation() const;
```

It is 0 before the first. A refused reading leaves it as it was, and so does a reading with a C of its own.

- `valid();`: Returns true when the filter runs: its design succeeded, or its model is discrete with a noise and an initial covariance that are positive semidefinite.

```cpp
constexpr bool valid() const;
```

- `covariance();`: Returns the covariance P of the estimate's error, formed from its factor on each call.

```cpp
constexpr Matrix<NX, NX, T> covariance() const;
```

- `covariance_factor();`: Returns the factor S of the covariance, P = S·Sᵀ, lower triangular, with a zero row for a state known exactly.

```cpp
constexpr const Matrix<NX, NX, T>& covariance_factor() const;
```

- `model();`: Returns the filter's discrete model.

```cpp
constexpr const StateSpace<NX, NU, NY, T, NW, NV>& model() const;
```

- `process_noise_covariance();`: Returns the covariance Q of the process noise per step, on the inputs of G.

```cpp
constexpr const Matrix<NW, NW, T>& process_noise_covariance() const;
```

- `measurement_noise_covariance();`: Returns the covariance R of the model's own reading, on the inputs of H.

```cpp
constexpr const Matrix<NV, NV, T>& measurement_noise_covariance() const;
```

- `set_state(x_new);`: Overwrites the estimate, as `state()` reports it, with the covariance and the last input kept.

```cpp
constexpr void set_state(const ColVec<NX, T>& x_new);
```

Use it between updates to clamp the estimate to a physical bound or to wrap an angle.

- `reset();`: Forgets the last input and the last status, with the estimate and its covariance kept.

```cpp
constexpr void reset();
```

The input returns to 0, or to the operating point's.

- `reset(x0, P0);`: Restarts the filter from an estimate and its covariance, with the noise kept.

```cpp
constexpr void reset(const ColVec<NX, T>& x0, const Matrix<NX, NX, T>& P0);
```

The last input, the innovation, and the last status are forgotten. A covariance that is not positive semidefinite and finite does not compile when constant-evaluated. At run time the covariance becomes the identity, and `valid()` is false until a reset with a good one.

| Argument | Meaning |
| --- | --- |
| `x0` | The estimate, as `state()` reports it. |
| `P0` | Its covariance, positive semidefinite; it may be singular. |

## Related functions

- `reading_variance(asd, noise_bandwidth);`: Computes the variance of one reading from its sensor's noise density, for the diagonal of `KalmanNoise::R`.

```cpp
template<typename T>
    requires damp::is_floating_point_v<T>
constexpr T reading_variance(T asd, T noise_bandwidth);
```

`asd` is the sensor's white-noise amplitude spectral density, one-sided, in units/√Hz as datasheets give it. `noise_bandwidth` is the equivalent noise bandwidth (ENBW) B of the filter the reading passes through before it is sampled, in Hz: the width of the ideal filter that passes the same noise power. The reading's variance is

$$
\sigma^2 = \int_0^\infty \mathrm{ASD}^2\,|H(f)|^2\,df = \mathrm{ASD}^2 \cdot B .
$$

| The sensor's filter | B |
| --- | --- |
| first order, −3 dB at f_c | (π/2)·f_c |
| second-order Butterworth, −3 dB at f_c | ≈ 1.11·f_c |
| an average over T (integrate and dump) | 1/(2T), the case behind MATLAB®'s R/Ts |
| otherwise | the noise bandwidth the datasheet gives |

The usual mistake is passing the −3 dB cutoff in place of B: it understates σ², by π/2 ≈ 1.57 for a first-order filter. The bandwidth is an argument, so a density is never scaled by Ts on its own.

Readings filtered below the Nyquist frequency are correlated from one sample to the next. A filter that takes them as white over-trusts them: model the sensor's filter as states of the plant, or raise σ².

Several readings combine on R's diagonal:

```cpp
constexpr double kAccelB = 1.57 * 50.0; // a first-order filter at 50 Hz
constexpr double kGyroB = 1.11 * 40.0;  // a second-order Butterworth at 40 Hz
constexpr design::KalmanNoise noise{
    .Q = Qc,
    .R = diag(reading_variance(2.0e-3, kAccelB), reading_variance(1.0e-4, kGyroB)),
};
```

Nothing is guarded: a NaN, or a negative bandwidth, reaches R, which the design refuses (`DesignStatus::bad_weights`).

| Argument | Meaning |
| --- | --- |
| `asd` | The noise's one-sided amplitude spectral density [units/√Hz]. |
| `noise_bandwidth` | The equivalent noise bandwidth B of the sensor's filter [Hz]. |

Returns: The variance of one reading [units²]

## Template arguments

| Argument | Meaning |
| --- | --- |
| `NX` | States of the filter: the model's, then the ND disturbance states. |
| `NU` | Inputs of the model. |
| `NY` | Outputs of the model. |
| `T` | Scalar type (default: float). |
| `NW` | Process-noise inputs of the model, the columns of G (default: one per state). |
| `NV` | Measurement-noise inputs of the model, the columns of H (default: one per output). |
| `ND` | Disturbance states among the NX, last (default: 0). |
| `Store` | Where the model and the noise are stored: members by default. `Law<kRes, T>::Recursive` names the type that holds them as constants. |

## Algorithm

The filter computes

$$
\hat x \leftarrow A \hat x + B u, \qquad P \leftarrow A P A^\top + G Q G^\top
$$

in `predict`, and in an update

$$
K = P C^\top (C P C^\top + R)^{-1}, \qquad
   \hat x \leftarrow \hat x + K (y - C \hat x - D u), \qquad
   P \leftarrow (I - K C) P .
$$

It holds the lower-triangular factor S of the covariance, $P = S S^\top$, and never P itself. A covariance stored as P loses its small eigenvalues once its condition number passes about 1/ε, which a prior far wider than a reading's noise reaches in float. The factor holds the square of that range. `predict` triangularizes $[A S,\ G Q^{1/2}]$ by Householder reflections. An update whitens the reading with the factor of its R, then applies Carlson's triangular update one row at a time.

## References

- "Optimal State Estimation" (Simon, 2006), §5.1
- "Discrete square root filtering: a survey of current techniques" (Kaminski, Bryson & Schmidt, 1971), IEEE TAC 16(6)
- "Fast triangular formulation of the square root filter" (Carlson, 1973), AIAA Journal 11(9)
