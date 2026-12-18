# UnscentedKalmanFilter

Runs an unscented Kalman filter, which estimates the state of a nonlinear model from sigma points, without a Jacobian.

Header <damp/estimation/ukf.hpp>, Category Estimation

## Description

The filter holds the continuous model ẋ = f(x, u), its sample time and its process noise. Each tick calls `predict(u)` with the input the plant holds over the coming period, and `update(h, y, R)` for each reading, with the function h(x, u) that predicts it. Readings can have any size, and arrive in any order and at any rate. The filter carries 2·NX + 1 points through f and h in place of a linearization, so it is accurate to the second order of any nonlinearity (the third for a Gaussian), where `ExtendedKalmanFilter` is accurate to the first. It costs more: f is evaluated 2·NX + 1 times as often as in that filter with a Jacobian.

```cpp
// a pendulum, θ from the bottom: θ̈ = −(g/l)·sin θ + u
constexpr auto pendulum = [](const ColVec<2, float>& x, const ColVec<1, float>& u) {
    return ColVec{x[1], (-9.81F * damp::sin(x[0])) + u[0]};
};
// the sensor reads sin θ
constexpr auto sin_theta = [](const ColVec<2, float>& x, const ColVec<1, float>&) { return ColVec{damp::sin(x[0])}; };

constexpr float kTs = 0.01F;
static constinit UnscentedKalmanFilter ukf{pendulum, kTs, {.Q = Qc}, x0, P0};
// each tick:
ukf.update(sin_theta, y, 1e-4F); // the reading, what predicts it, and its variance
u = law.step(ukf.state());
ukf.predict(u);                  // to the next sample, with the input applied now
```

#### Passing a model

The model f is a callable that takes the state, a `ColVec<NX, T>`, and the input, a `ColVec<NU, T>`, and returns ẋ as a `ColVec<NX, T>`. It is a lambda without a capture, or a struct with a call operator, whose members can hold the parameters. The filter reads NX, NU, and T from its signature. A function h that predicts a reading takes the same two arguments and returns the reading as a `ColVec<NY, T>`. The u it gets is that of the last `predict`. The same objects work on `ExtendedKalmanFilter`, and their Jacobians, if they have any, are not used here.

#### Process noise

The noise is a `KalmanNoise` whose Q is a density on ẋ, NX × NX, as `design::kalman` takes one on a continuous plant, so the same Q means the same at any sample time. It has no R, as each reading brings its own: the covariance of that reading as the firmware gets it.

#### Sigma points

The constructor's last argument, an `UnscentedParams`, sets where the points lie and how they are weighted. `alpha` is their spread about the estimate, 0.5 by default in float and 10⁻³ in double. Such a small spread loses its differences to rounding in float. `beta` is 2 by default, which suits a Gaussian, and `kappa`, a second spread, is 0. If one of them is not finite, or α²·(NX + κ) is not positive, the points lie at √NX times the columns of the covariance's factor.

#### Refusals

An update is refused, with the estimate and the covariance unchanged, for a reading that is not finite, an h that is not finite at a sigma point, an R that is not positive semidefinite, or a singular innovation covariance. `last_status()` says so, and the filter runs on. An R with a zero variance is a perfect measurement.

`valid()` is false for a filter whose Ts is not finite and positive, or whose Q or P₀ is not positive semidefinite and finite. None of these compiles when constant-evaluated. It also becomes false when f is not finite at a sigma point in `predict`. The estimate then stays as it was, `predict` changes nothing and every update is refused, until a `reset(x0, P0)`.

#### Cost

`predict` evaluates f 4·(2·NX + 1) times, one RK4 step per sigma point, and an update evaluates h 2·NX + 1 times. The counts are fixed, so the worst-case time is bounded.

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

## Object functions

- `predict(u);`: Propagates the estimate and its covariance over one sample time with the input `u`.

```cpp
constexpr void predict(const ColVec<NU, T>& u);
```

A filter that is not `valid()` changes nothing. When f gives a value that is not finite at a sigma point, the estimate and the covariance stay as they were, and `valid()` is false until a `reset(x0, P0)`.

| Argument | Meaning |
| --- | --- |
| `u` | The input the plant holds over the period. The updates that follow pass it to h. |

- `update(h, y, R);`: Corrects the estimate with a reading of any size, given the function that predicts it.

```cpp
template<typename H, size_t NY>
    requires Measurement<H, NX, NU, NY, T>
constexpr void update(const H& h, const ColVec<NY, T>& y, const Matrix<NY, NY, T>& R);
```

A refused reading changes nothing, and `last_status()` says so.

| Argument | Meaning |
| --- | --- |
| `h` | Callable h(x, u) that returns the predicted reading. |
| `y` | The reading, NY entries. |
| `R` | Covariance of the reading's noise, positive semidefinite. A row with no variance is a perfect measurement. |

- `state();`: Returns the estimate of the state.

```cpp
constexpr const ColVec<NX, T>& state() const;
```

- `last_status();`: Returns whether the last update took its reading (`ok`) or refused it (`refused`), with the estimate and the covariance unchanged.

```cpp
constexpr UpdateStatus last_status() const;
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

- `model();`: Returns the model ẋ = f(x, u).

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

- `set_state(x_new);`: Overwrites the estimate, to clamp it or to wrap an angle between updates, with the covariance and the last input kept.

```cpp
constexpr void set_state(const ColVec<NX, T>& x_new);
```

- `reset();`: Forgets the last input and the last status, with the estimate and its covariance kept.

```cpp
constexpr void reset();
```

- `reset(x0, P0);`: Restarts the filter from an estimate and its covariance, with the model, the noise, and the sigma points' parameters kept.

```cpp
constexpr void reset(const ColVec<NX, T>& x0, const Matrix<NX, NX, T>& P0);
```

The last input and the last status are forgotten. A covariance that is not positive semidefinite and finite does not compile when constant-evaluated. At run time the covariance becomes the identity, and `valid()` is false until a reset with a good one.

| Argument | Meaning |
| --- | --- |
| `x0` | The estimate. |
| `P0` | Its covariance, positive semidefinite; it may be singular. |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `Model` | The model ẋ = f(x, u): a struct with a call operator, or a lambda's type. |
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
