# UnscentedKalmanFilter

Runs an unscented Kalman filter, which estimates the state of a nonlinear model from sigma points, without a Jacobian.

Header <damp/estimation/ukf.hpp>, Category Kalman filters and observers

## Description

The filter holds the continuous model ẋ = f(x, u), its sample time and its process noise. Each tick calls `predict(u)` with the input the plant holds over the coming period, and `update(h, y, R)` for each reading, with the function h(x, u) that predicts it. Readings can have any size, and arrive in any order and at any rate. The filter carries 2·NX + 1 points through f and h in place of a linearization, so it is accurate to the second order of any nonlinearity (the third for a Gaussian), where `ExtendedKalmanFilter` is accurate to the first. It costs more: f is evaluated 2·NX + 1 times as often as in that filter with a Jacobian.

```cpp
// a pendulum, θ from the bottom: θ̈ = −(g/l)·sin θ + u
constexpr auto pendulum = [](const ColVec<2, float>& x, const ColVec<1, float>& u) {
    return ColVec{x[1], (-9.81F * damp::sin(x[0])) + u[0]};
};
// the sensor reads sin θ
constexpr auto sin_theta = [](const ColVec<2, float>& x, const ColVec<1, float>&) { return ColVec{damp::sin(x[0])}; };

constexpr float  kTs = 0.01F;
constexpr Matrix kQc{{0.0F, 0.0F}, {0.0F, 0.1F}}; // a density on θ̈ [(rad/s²)²·s]
constexpr ColVec kX0{0.5F, 0.0F};                 // the estimate it starts from
constexpr Matrix kP0{{0.1F, 0.0F}, {0.0F, 0.1F}};  // and its covariance
static constinit UnscentedKalmanFilter ukf{pendulum, kTs, {.Q = kQc}, kX0, kP0};

// Each tick: the sensor's sin θ, a law on the estimate, then the prediction with its command
float tick(float sin_read) {
    ukf.update(sin_theta, ColVec{sin_read}, 1e-4F); // the reading, what predicts it, and its variance
    const float u = -(2.0F * ukf.state()[1]);         // a damping law on the speed
    ukf.predict(ColVec{u});                           // to the next sample, with the input applied now
    return u;
}
```

#### Passing a model

The model f is a callable that takes the state, a `ColVec<NX, T>`, and the input, a `ColVec<NU, T>`, and returns ẋ as a `ColVec<NX, T>`. It is a lambda without a capture, or a struct with a call operator, whose members can hold the parameters. The filter reads NX, NU, and T from its signature. A function h that predicts a reading takes the same two arguments and returns the reading as a `ColVec<NY, T>`. The u it gets is that of the last `predict`. The same objects work on `ExtendedKalmanFilter`, and their Jacobians, if they have any, are not used here.

A reading that wraps, a heading or a bearing, gives a member `residual(y, y_hat)` that returns y less ŷ the short way round (`ResidualMeasurement`): the update forms its innovation with it, and the differences of its sigma points' images too, which straddle the cut near ±π.

#### Process noise

The noise is a `KalmanNoise` whose Q is a density on ẋ, NX × NX, as `design::kalman` takes one on a continuous plant, so the same Q means the same at any sample time. It has no R, as each reading brings its own: the covariance of that reading as the firmware gets it.

#### Discrete model

A model xₖ₊₁ = f(xₖ, uₖ) that is discrete to begin with says so with a member `sample_time()` (`DiscreteDynamics`), or is wrapped as `DiscreteModel{f, kTs}`. The filter is then built without a sample time, as the model gives it, and `predict` carries each sigma point by one evaluation of f: $P \leftarrow \mathrm{UT}_f(\hat x, P) + Q_d$. Q is then a covariance per step, as `design::kalman` takes one on a discrete plant, and `process_noise_covariance()` returns it.

#### Sigma points

The constructor's last argument, an `UnscentedParams`, sets where the points lie and how they are weighted. `alpha` is their spread about the estimate, 0.5 by default in float and 10⁻³ in double. Such a small spread loses its differences to rounding in float. `beta` is 2 by default, which suits a Gaussian, and `kappa`, a second spread, is 0. If one of them is not finite, or α²·(NX + κ) is not positive, the points lie at √NX times the columns of the covariance's factor.

#### Innovation, gating, and timing

`nis()` reads the normalized innovation squared of the last reading, νᵀ S⁻¹ ν with S its innovation covariance, and `log_likelihood()` its Gaussian log-likelihood. An update given an `InnovationGate`, `update(h, y, R, {.max_nis = 11.34F})`, rejects a reading whose NIS passes it (`rejected`, nothing changed), for a GNSS or an encoder glitch. `predict(u, dt)` steps over a dt of its own, for readings that arrive with their time stamps, and `set_process_noise(Q)` replaces Q at run time. `step(h, y, R, u)` is `predict(u)` and one update, for a filter with one reading.

#### Restart

`reset()` returns the filter to the estimate x0 and the covariance P0 it was constructed with, as MATLAB®'s `reset` and the Reset port of Simulink®'s Kalman Filter block do, and forgets the last input, status, and NIS. `reset(x0, P0)` restarts it from another estimate and covariance, and `set_state(x)` moves the estimate alone.

#### Refusals

An update is refused, with the estimate and the covariance unchanged, for a gate whose threshold is not finite and positive, a reading that is not finite, an h that is not finite at a sigma point, an R that is not positive semidefinite, or a singular innovation covariance. `last_status()` says so, and the filter runs on. An R with a zero variance is a perfect measurement.

`valid()` is false for a filter whose Ts is not finite and positive, or whose Q or P₀ is not positive semidefinite and finite. None of these compiles when constant-evaluated. It also becomes false when f is not finite at a sigma point in `predict`. The estimate then stays as it was, `predict` changes nothing and every update is refused, until a `reset()` or a `reset(x0, P0)`.

#### Cost

`predict` evaluates f 4·(2·NX + 1) times, one RK4 step per sigma point, or 2·NX + 1 times on a discrete model, and an update evaluates h 2·NX + 1 times. The counts are fixed, so the worst-case time is bounded.

## Construction

- `UnscentedKalmanFilter();`: Constructs a filter with no model, which is not `valid()` until it is assigned one.

```cpp
constexpr UnscentedKalmanFilter();
```

- `UnscentedKalmanFilter(model, Ts, noise, x0, P0, unscented);`: Constructs the filter from its model, its sample time, its process noise, and the initial estimate.

```cpp
constexpr UnscentedKalmanFilter(const Model& model,
                                T Ts,
                                const Noise& noise,
                                const ColVec<NX, T>& x0 = ColVec<NX, T>{},
                                const Matrix<NX, NX, T>& P0 = Matrix<NX, NX, T>::identity(),
                                const UnscentedParams<T>& unscented = UnscentedParams<T>{});
```

A Ts that is not finite and positive, or a Q or a P0 that is not positive semidefinite and finite, does not compile when constant-evaluated. At run time `valid()` is false and the filter changes nothing.

| Argument | Meaning |
| --- | --- |
| `model` | The model ẋ = f(x, u), a callable. |
| `Ts` | Sample time that `predict` integrates over [s], > 0. |
| `noise` | The process noise, a `KalmanNoise` with Q alone: a density on ẋ, NX × NX, positive semidefinite. |
| `x0` | Initial estimate (default: 0). |
| `P0` | Initial covariance, positive semidefinite (default: the identity). |
| `unscented` | Spread and weights of the sigma points, α, β, and κ (see Sigma points). |

- `UnscentedKalmanFilter(model, noise, x0, P0, unscented);`: Constructs the filter from a discrete model, its process noise, and the initial estimate.

```cpp
constexpr UnscentedKalmanFilter(const Model& model,
                                const Noise& noise,
                                const ColVec<NX, T>& x0 = ColVec<NX, T>{},
                                const Matrix<NX, NX, T>& P0 = Matrix<NX, NX, T>::identity(),
                                const UnscentedParams<T>& unscented = UnscentedParams<T>{});
```

The sample time is the model's `sample_time()`. One that is not finite and positive, or a Q or a P0 that is not positive semidefinite and finite, does not compile when constant-evaluated. At run time `valid()` is false and the filter changes nothing.

| Argument | Meaning |
| --- | --- |
| `model` | The model xₖ₊₁ = f(xₖ, uₖ), a callable with a member `sample_time()`. |
| `noise` | The process noise, a `KalmanNoise` with Q alone: a covariance per step, NX × NX, positive semidefinite. |
| `x0` | Initial estimate (default: 0). |
| `P0` | Initial covariance, positive semidefinite (default: the identity). |
| `unscented` | Spread and weights of the sigma points, α, β, and κ (see Sigma points). |

## Object functions

- `predict(u);`: Propagates the estimate and its covariance over one sample time with the input `u`.

```cpp
constexpr void predict(const ColVec<NU, T>& u);
```

A filter that is not `valid()` changes nothing. When f gives a value that is not finite at a sigma point, the estimate and the covariance stay as they were, and `valid()` is false until a `reset()` or a `reset(x0, P0)`.

| Argument | Meaning |
| --- | --- |
| `u` | The input the plant holds over the period. The updates that follow pass it to h. |

- `predict(u, dt);`: Propagates the estimate and its covariance over a step of `dt` with the input `u`: for a model ticked by events, by time-stamped messages, or by a timer with jitter.

```cpp
constexpr void predict(const ColVec<NU, T>& u, T dt);
```

The step is the one `predict(u)` takes over Ts, with dt in its place: the process noise added is Q_c·dt, from the factor of Q_c taken once. A dt that is not finite and positive changes nothing, and neither does a filter that is not `valid()`. A dt far above Ts can leave RK4's region of stability on a stiff model: split it.

| Argument | Meaning |
| --- | --- |
| `u` | The input the plant holds over the step. The updates that follow pass it to h. |
| `dt` | The step [s], > 0. |

- `update(h, y, R);`: Corrects the estimate with a reading of any size, given the function that predicts it.

```cpp
template<typename H, size_t NY>
    requires Measurement<H, NX, NU, NY, T>
constexpr void update(const H& h, const ColVec<NY, T>& y, const Matrix<NY, NY, T>& R);
```

A refused reading changes nothing, and `last_status()` says so. `nis()` and `log_likelihood()` read what the update made of it.

| Argument | Meaning |
| --- | --- |
| `h` | Callable h(x, u) that returns the predicted reading, with an optional `residual(y, y_hat)` for a reading that wraps. |
| `y` | The reading, NY entries. |
| `R` | Covariance of the reading's noise, positive semidefinite. A row with no variance is a perfect measurement. |

- `update(h, y, R, gate);`: Corrects the estimate with a reading unless its NIS passes the gate's threshold.

```cpp
template<typename H, size_t NY>
    requires Measurement<H, NX, NU, NY, T>
constexpr void update(const H& h,
                      const ColVec<NY, T>& y,
                      const Matrix<NY, NY, T>& R,
                      const InnovationGate<T>& gate);
```

A reading the gate rejects changes nothing, `last_status()` is `rejected`, and `nis()` gives the NIS that failed. The update forms the NIS before it applies any row of the reading.

| Argument | Meaning |
| --- | --- |
| `h` | Callable h(x, u) that returns the predicted reading, as `update(h, y, R)` takes it. |
| `y` | The reading, NY entries. |
| `R` | Covariance of the reading's noise, positive semidefinite. |
| `gate` | The largest NIS taken, a χ² quantile for NY degrees of freedom: `{.max_nis = 11.34F}` rejects 1 % of good readings of 3 entries. |

- `step(h, y, R, u);`: Runs one tick with one reading: predicts with the input applied over the last period, then corrects.

```cpp
template<typename H, size_t NY>
    requires Measurement<H, NX, NU, NY, T>
constexpr const ColVec<NX, T>& step(const H& h,
                                    const ColVec<NY, T>& y,
                                    const Matrix<NY, NY, T>& R,
                                    const ColVec<NU, T>& u);
```

When the reading is refused the prediction stands, and `last_status()` says so. A filter with several readings calls `predict` and an update for each.

| Argument | Meaning |
| --- | --- |
| `h` | The function that predicts the reading, as `update(h, y, R)` takes it. |
| `y` | The reading taken now. |
| `R` | Covariance of the reading's noise, positive semidefinite. |
| `u` | The input applied over the period before the reading. |

Returns: The estimate, as `state()` gives it.

- `step(h, y, R, u, dt);`: Runs one tick over a step of `dt`: `predict(u, dt)`, then the update with the reading.

```cpp
template<typename H, size_t NY>
    requires Measurement<H, NX, NU, NY, T>
constexpr const ColVec<NX, T>& step(const H& h,
                                    const ColVec<NY, T>& y,
                                    const Matrix<NY, NY, T>& R,
                                    const ColVec<NU, T>& u,
                                    T dt);
```

- `state();`: Returns the estimate of the state.

```cpp
constexpr const ColVec<NX, T>& state() const;
```

- `set_state(x_new);`: Overwrites the estimate, to clamp it or to wrap an angle between updates, with the covariance and the last input kept.

```cpp
constexpr void set_state(const ColVec<NX, T>& x_new);
```

- `reset();`: Restarts the filter from the estimate and the covariance it was constructed with, and forgets the last input, the last status, and the last reading's NIS.

```cpp
constexpr void reset();
```

The filter holds that start, x₀ and the factor of P₀, NX + NX² scalars, so the restart factors nothing. A filter whose P₀ did not factor is not `valid()` again after it. `reset(x0, P0)` restarts it elsewhere.

- `reset(x0, P0);`: Restarts the filter from an estimate and its covariance, with the model, the noise, and the sigma points' parameters kept.

```cpp
constexpr void reset(const ColVec<NX, T>& x0, const Matrix<NX, NX, T>& P0);
```

The last input and the last status are forgotten, and the start that `reset()` returns to is kept. A covariance that is not positive semidefinite and finite does not compile when constant-evaluated. At run time the covariance becomes the identity, and `valid()` is false until a reset with a good one.

| Argument | Meaning |
| --- | --- |
| `x0` | The estimate. |
| `P0` | Its covariance, positive semidefinite; it may be singular. |

- `last_status();`: Returns whether the last update took its reading (`ok`), refused it (`refused`), or its gate rejected it (`rejected`), with the estimate and the covariance unchanged.

```cpp
constexpr UpdateStatus last_status() const;
```

- `nis();`: Returns the normalized innovation squared νᵀ·S⁻¹·ν of the last reading taken or rejected, S = P_yy + R: 0 before any.

```cpp
constexpr T nis() const;
```

- `log_likelihood();`: Returns the Gaussian log-likelihood of the last reading taken or rejected, −½(NIS + log det S + NY·log 2π): 0 before any.

```cpp
constexpr T log_likelihood() const;
```

- `valid();`: Returns true when the filter runs: its sample time and its covariances are usable, and every `predict` since the last reset gave a finite state.

```cpp
constexpr bool valid() const;
```

- `covariance();`: Returns the covariance P of the estimate's error, formed from its factor on each call.

```cpp
constexpr Matrix<NX, NX, T> covariance() const;
```

- `covariance_factor();`: Returns the factor S of the covariance, P = S·Sᵀ, lower triangular.

```cpp
constexpr const Matrix<NX, NX, T>& covariance_factor() const;
```

- `process_noise_density();`: Returns the process-noise density on ẋ, as given.

```cpp
constexpr const Matrix<NX, NX, T>& process_noise_density() const;
```

- `process_noise_covariance();`: Returns the process-noise covariance per step of a discrete model, as given.

```cpp
constexpr const Matrix<NX, NX, T>& process_noise_covariance() const;
```

- `model();`: Returns the model ẋ = f(x, u), or xₖ₊₁ = f(xₖ, uₖ).

```cpp
constexpr const Model& model() const;
```

- `params();`: Returns the spread and the weights of the sigma points, as given.

```cpp
constexpr const UnscentedParams<T>& params() const;
```

- `sample_time();`: Returns the sample time that `predict` integrates over [s], or 0 when the one given was not finite and positive.

```cpp
constexpr T sample_time() const;
```

- `weights();`: Returns the sigma points' spread and the centre's weight, as the filter took them from its `params()`.

```cpp
constexpr Weights weights() const;
```

- `set_process_noise(Q);`: Replaces the process noise, for an adaptive Q or tuning on the device.

```cpp
constexpr bool set_process_noise(const Matrix<NX, NX, T>& Q);
```

Q is factored once, here. One that is not positive semidefinite and finite is refused: false, and nothing changed. The estimate, the covariance, and `valid()` are kept.

| Argument | Meaning |
| --- | --- |
| `Q` | The noise as the constructor takes it, NX × NX, positive semidefinite: a density on ẋ, or a covariance per step on a discrete model. |

Returns: true when the density was taken.

## Returned types

### `UnscentedParams`

Sets where an `UnscentedKalmanFilter`'s sigma points lie, and how they are weighted.

The points lie at $\sqrt{n + \lambda}$ times the columns of the covariance's factor, with n the states and $\lambda = \alpha^2 (n + \kappa) - n$.

| Field | Type | Meaning |
| --- | --- | --- |
| `alpha` | `T` | Spread α of the sigma points, 0.5 by default in float and 10⁻³ in double. In float 10⁻³ would leave n + λ near 10⁻⁶·n, and lose the points' differences to rounding. |
| `beta` | `T` | Weight β of what is known of the prior's distribution (default 2, for a Gaussian). |
| `kappa` | `T` | Second spread κ, usually 0 or 3 − n (default 0). |

### `Weights`

Holds the sigma points' spread and the centre's weight that `predict` and `update` use, from the `params()`.

| Field | Type | Meaning |
| --- | --- | --- |
| `gamma` | `T` | γ = √(n + λ): the points lie at x̂ ± γ·sⱼ, sⱼ the covariance factor's columns. |
| `center` | `T` | The weight of the centre's second-difference term: β − α², or W₀ᶜ when `about_mean`. |
| `about_mean` | `bool` | Whether the second differences are taken about the transform's mean, not the centre's image. |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `Model` | The model ẋ = f(x, u), or xₖ₊₁ = f(xₖ, uₖ) with a `sample_time()`: a struct with a call operator, or a lambda's type. |
| `T` | Scalar type (default: the model's). |

## Algorithm

The filter estimates the state of

$$
\dot x = f(x, u) + w, \qquad y_k = h(x_k, u_k) + v_k ,
$$

with w white of density $Q_c$ and $v_k$ of covariance R, and u held over each sample time. With φ one RK4 step of f, and $\mathrm{UT}$ the unscented transform, `predict` computes

$$
P \leftarrow \mathrm{UT}_\phi\bigl(\hat x,\; P + \tfrac{T_s}{2} Q_c\bigr) + \tfrac{T_s}{2} Q_c .
$$

On a linear model this is the `ExtendedKalmanFilter`'s `predict`.

The filter holds the triangular factor S of the covariance, $P = S S^\top$, and draws the points $\hat x$ and $\hat x \pm \gamma s_j$ from its columns $s_j$. Here n is NX, $\lambda = \alpha^2 (n + \kappa) - n$ and $\gamma = \sqrt{n + \lambda}$. The images under g, which is φ in `predict` and h in an update, enter as differences:

$$
d_j = \frac{g(\hat x + \gamma s_j) - g(\hat x - \gamma s_j)}{2\gamma}, \qquad
   e_j = \frac{g(\hat x + \gamma s_j) + g(\hat x - \gamma s_j) - 2\,g(\hat x)}{2\gamma} .
$$

The transform's mean is $g(\hat x) + m$ with $m = \gamma^{-1}\sum_j e_j$. With D and E the matrices of the columns $d_j$ and $e_j$, its covariances are

$$
\operatorname{cov}(g) = D D^\top + E E^\top + (\beta - \alpha^2)\, m m^\top, \qquad
   \operatorname{cov}(x, g) = S D^\top .
$$

This is the scaled transform rearranged, and no weight in it is negative for β ≥ α². In the usual form, with β = 2 and κ = 0, the center's weight $4 - \alpha^2 - \alpha^{-2}$ is negative for α below about 0.52, and is about −10⁶ at α = 10⁻³, where it cancels most of the other terms.

- `predict` triangularizes $[D,\ E,\ \sqrt{\beta - \alpha^2}\,m,\ \Gamma]$ by Householder reflections, with $\Gamma \Gamma^\top = \tfrac{T_s}{2} Q_c$.

- An update takes D as the reading's matrix on the factor, with the noise $R + E E^\top + (\beta - \alpha^2)\, m m^\top$, and applies Carlson's triangular update. This is the usual $K = P_{xy} P_{yy}^{-1}$ and $P \leftarrow P - K P_{yy} K^\top$ on the factor.

The square-root filter of van der Merwe and Wan needs a Cholesky downdate in every update, which fails in rounding when the result is near singular. Here a downdate is needed only for β < α² with κ < 0. One that fails refuses the reading, or in `predict` makes `valid()` false.

## Compare with MATLAB®

Compare with MATLAB®'s unscentedKalmanFilter, whose state transition is discrete and whose `ProcessNoise` is a covariance per step. Here the model is continuous and the noise a density.

## References

- "The Unscented Kalman Filter for Nonlinear Estimation" (Wan & van der Merwe, 2000)
- "The square-root unscented Kalman filter for state and parameter-estimation" (van der Merwe & Wan, 2001), ICASSP
- "The scaled unscented transformation" (Julier, 2002), ACC (the weights)
- "New developments in state estimation for nonlinear systems" (Nørgaard, Poulsen & Ravn, 2000), Automatica 36(11) (the first and second differences on the factor's columns)
- "Optimal State Estimation" (Simon, 2006), §14.3 and §8.1 (continuous-time white noise)
