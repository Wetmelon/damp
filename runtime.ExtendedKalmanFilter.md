# ExtendedKalmanFilter

Runs an extended Kalman filter, which estimates the state of a nonlinear model by linearizing it at the estimate.

Header <damp/estimation/ekf.hpp>, Category Estimation

## Description

The filter holds the continuous model ẋ = f(x, u), its sample time, and its process noise. Each tick calls `predict(u)` with the input the plant holds over the coming period, and `update(h, y, R)` for each reading, with the function h(x, u) that predicts it. Readings can have any size, and arrive in any order and at any rate. Where the nonlinearity is strong, `UnscentedKalmanFilter` takes the same model without a Jacobian. For a linear model, use `KalmanFilter`.

```cpp
// a damped pendulum, θ from the upright: θ̈ = (g/l)·sin θ − c·θ̇ + u
struct Pendulum {
    float g_over_l = 9.81F, c = 0.5F;
    constexpr ColVec<2, float> operator()(const ColVec<2, float>& x, const ColVec<1, float>& u) const {
        return {x[1], (g_over_l * damp::sin(x[0])) - (c * x[1]) + u[0]};
    }
    constexpr DynamicsJacobian<2, 1, float> jacobian(const ColVec<2, float>& x, const ColVec<1, float>&) const { // optional
        return {.A = {{0.0F, 1.0F}, {g_over_l * damp::cos(x[0]), -c}}, .B = {{0.0F}, {1.0F}}};
    }
};
// the encoder reads the angle
constexpr auto angle = [](const ColVec<2, float>& x, const ColVec<1, float>&) { return ColVec{x[0]}; };

constexpr float kTs = 0.01F;
static constinit ExtendedKalmanFilter ekf{Pendulum{}, kTs, {.Q = Qc}, x0, P0};
// each tick:
ekf.update(angle, y, 1e-6F); // the reading, what predicts it, and its variance
u = law.step(ekf.state());
ekf.predict(u);              // to the next sample, with the input applied now
```

#### Passing a model

The model f is a callable that takes the state, a `ColVec<NX, T>`, and the input, a `ColVec<NU, T>`, and returns ẋ as a `ColVec<NX, T>`. It is a lambda without a capture, or a struct with a call operator, whose members can hold the parameters. The filter reads NX, NU, and T from its signature. A function h that predicts a reading takes the same two arguments and returns the reading as a `ColVec<NY, T>`. The u it gets is that of the last `predict`.

Either one can give its Jacobians in a member `jacobian(x, u)`. That of the model returns a `DynamicsJacobian<NX, NU, T>` with A = ∂f/∂x and B = ∂f/∂u, and that of a reading a `MeasurementJacobian<NX, NU, NY, T>` with C = ∂h/∂x and D = ∂h/∂u. The filter reads A and C. A reading's can also return C alone as a `PatternMatrix`, whose zeros then cost nothing. Without the member, the filter takes central differences, with a step of ∛ε·max(|xᵢ|, 1) on state i. A state much smaller than 1 is then stepped by more than its own size, above all in float, where ∛ε is about 5·10⁻³. Scale such a state to order 1, or give the Jacobian.

#### Process noise

The noise is a `KalmanNoise` whose Q is a density on ẋ, NX × NX, as `design::kalman` takes one on a continuous plant, so the same Q means the same at any sample time. It has no R, as each reading brings its own: the covariance of that reading as the firmware gets it.

#### Refusals

An update is refused, with the estimate and the covariance unchanged, for a reading or an h that is not finite, an R that is not positive semidefinite, or a singular innovation covariance. `last_status()` says so, and the filter runs on. An R with a zero variance is a perfect measurement.

`valid()` is false for a filter whose Ts is not finite and positive, or whose Q or P₀ is not positive semidefinite and finite. None of these compiles when constant-evaluated. It also becomes false when a `predict` gives a state or a Jacobian that is not finite. The estimate then stays as it was, `predict` changes nothing, and every update is refused, until a `reset(x0, P0)`.

#### Cost

`predict` evaluates f 4 times and its Jacobian once, or f 2·NX more times without one. An update evaluates h once and its Jacobian once, or h 2·NX more times. The counts are fixed, so the worst-case time is bounded.

## Construction

- `ExtendedKalmanFilter();`: Constructs a filter with no model, which is not `valid()` until it is assigned one.

```cpp
constexpr ExtendedKalmanFilter();
```

- `ExtendedKalmanFilter(model, Ts, noise, x0, P0);`: Constructs the filter from its model, its sample time, its process noise, and the initial estimate.

```cpp
constexpr ExtendedKalmanFilter(const Model& model,
                               T Ts,
                               const Noise& noise,
                               const ColVec<NX, T>& x0 = ColVec<NX, T>{},
                               const Matrix<NX, NX, T>& P0 = Matrix<NX, NX, T>::identity());
```

A Ts that is not finite and positive, or a Q or a P0 that is not positive semidefinite and finite, does not compile when constant-evaluated. At run time `valid()` is false and the filter changes nothing.

| Argument | Meaning |
| --- | --- |
| `model` | The model ẋ = f(x, u), a callable. |
| `Ts` | Sample time that `predict` integrates over [s], > 0. |
| `noise` | The process noise, a `KalmanNoise` with Q alone: a density on ẋ, NX × NX, positive semidefinite. |
| `x0` | Initial estimate (default: 0). |
| `P0` | Initial covariance, positive semidefinite (default: the identity). |

## Object functions

- `predict(u);`: Propagates the estimate and its covariance over one sample time with the input `u`.

```cpp
constexpr void predict(const ColVec<NU, T>& u);
```

A filter that is not `valid()` changes nothing. When f or its Jacobian gives a value that is not finite, the estimate and the covariance stay as they were, and `valid()` is false until a `reset(x0, P0)`.

| Argument | Meaning |
| --- | --- |
| `u` | The input the plant holds over the period. The updates that follow pass it to h. |

- `update(h, y, R);`: Corrects the estimate with a reading of any size, given the function that predicts it.

```cpp
template<typename H, size_t NY>
    requires Measurement<H, NX, NU, NY, T>
constexpr void update(const H& h, const ColVec<NY, T>& y, const Matrix<NY, NY, T>& R);
```

A refused reading changes nothing, and `last_status()` says so. The filter keeps no innovation: it is y − h(x̂, u) at the estimate before the update, which you can form with the same h.

| Argument | Meaning |
| --- | --- |
| `h` | Callable h(x, u) that returns the predicted reading, with an optional `jacobian(x, u)`. |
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

- `sample_time();`: Returns the sample time that `predict` integrates over [s], or 0 when the one given was not finite and positive.

```cpp
constexpr T sample_time() const;
```

- `set_state(x_new);`: Overwrites the estimate, with the covariance and the last input kept.

```cpp
constexpr void set_state(const ColVec<NX, T>& x_new);
```

Use it between updates to clamp the estimate to a physical bound or to wrap an angle. With readings taken one at a time, a clamp between them holds the bound for the next reading, which a clamp after one update with all of them cannot.

- `reset();`: Forgets the last input and the last status, with the estimate and its covariance kept.

```cpp
constexpr void reset();
```

- `reset(x0, P0);`: Restarts the filter from an estimate and its covariance, with the model and the noise kept.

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

with w white of density $Q_c$ and $v_k$ of covariance R, and u held over each sample time. `predict` moves the estimate by one classical RK4 step of f. The covariance takes the Jacobian of that step with $A = \partial f/\partial x$ held at its start: with $M = A T_s$,

$$
\Phi = I + M + \tfrac{1}{2}M^2 + \tfrac{1}{6}M^3 + \tfrac{1}{24}M^4 , \qquad
   P \leftarrow \Phi\,\bigl(P + \tfrac{T_s}{2} Q_c\bigr)\,\Phi^\top + \tfrac{T_s}{2} Q_c .
$$

This leaves out the change of A over the step, a term of order $T_s^2$. The noise is integrated by the trapezoidal rule, which differs from the exact integral by about $(\|A\| T_s)^2/12$ of it. An update linearizes h at the estimate, with $C = \partial h/\partial x$:

$$
K = P C^\top (C P C^\top + R)^{-1}, \qquad
   \hat x \leftarrow \hat x + K\,\bigl(y - h(\hat x, u)\bigr), \qquad
   P \leftarrow (I - K C) P .
$$

As in `KalmanFilter`, the filter holds the triangular factor S of the covariance, $P = S S^\top$, so a prior far wider than a reading's noise holds in float. `predict` updates it by Householder reflections and an update by Carlson's triangular form, one row of the whitened reading at a time.

## References

- "Optimal State Estimation" (Simon, 2006), §13.2.3 (discrete-time EKF) and §8.1 (discrete-time and continuous-time white noise)
- "Solving Ordinary Differential Equations II" (Hairer & Wanner, 1996), §IV.2 (RK4 stability function)
- "Fast triangular formulation of the square root filter" (Carlson, 1973), AIAA Journal 11(9)
