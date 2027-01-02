# Dynamics, measurements, and friction

Describes a nonlinear plant by your own equations, ẋ = f(x, u) and y = h(x, u), with their Jacobians if you have them. Marks equations that are discrete already, x⁺ = f(x, u), with `DiscreteModel`, and steps and differentiates continuous ones. Models friction: the static Stribeck curve and the dynamic `LuGre` model.

Header <damp/systems/model_concepts.hpp>, Header <damp/systems/dynamics.hpp>, Header <damp/systems/friction.hpp>, Category Nonlinear models

## Overview

Nonlinear models have one shape, written once: Dynamics ẋ = f(x, u) and Measurement y = h(x, u). The same objects drive `design::linearize`, `design::trim`, the `ExtendedKalmanFilter`, the `UnscentedKalmanFilter`, and the `sim::simulate`* plants. A model may carry its own Jacobians (`AnalyticDynamics`, `AnalyticMeasurement`); without them the consumers take central differences. A `DiscreteDynamics` steps xₖ₊₁ = f(xₖ, uₖ) instead, and a `ResidualMeasurement` forms its own innovation.

A continuous `Dynamics` model is stepped over a sample time by one classical RK4 step with the input held, in the extended and unscented Kalman filters, and differentiated by `design::linearize` and the filters: with the model's own `jacobian(x, u)` where it has one, else by central differences. A model that is already discrete, xₖ₊₁ = f(xₖ, uₖ), such as an identified one or one you stepped yourself, goes in a `DiscreteModel` with its period, and the filters then step it as it is.

Unit-agnostic: force and speed (N, m/s) for a linear axis, torque and speed (N·m, rad/s, or turns/s) for a rotary one; keep the parameters in the same units.

- `stribeck_force`: the steady sliding friction as a function of speed. A static map, so it jumps by 2·Fc through zero speed; an optional smoothing band (`smooth_sign`) removes the jump when it is used as feedforward.

- `LuGre`: friction with one internal state, the average bristle deflection z. Before breakaway the contact behaves as a stiff spring (presliding, a few µm), at steady sliding it is exactly the Stribeck curve, and the force is continuous through zero speed with no smoothing. The same object serves as a plant model (simulation) and as a compensator (run it on the reference speed and add its force as feedforward). It is also a Dynamics model ż = f(z, v), for `design::linearize`, the EKF, and the simulators.

`design::fit_friction` (identification/friction.hpp) finds the static part of the parameters from measurements.

## Dynamics

Models continuous-time nonlinear dynamics, ẋ = f(x, u): a callable returning ẋ as a `ColVec`<NX, T>.

A lambda, a function, or a struct with `operator()`. The same object is the model of `design::linearize` (A and B at an operating point), of `ExtendedKalmanFilter` and `UnscentedKalmanFilter` (each holds it, reads NX and NU from its call operator, and integrates it over its sample time with one RK4 step) and the plant of the continuous `sim::simulate`* functions. Time does not enter: a time-varying model carries t as a state or captures it.

A model may also provide its Jacobians through a member jacobian(x, u) returning `DynamicsJacobian` {A = ∂f/∂x, B = ∂f/∂u} (`AnalyticDynamics`). Every consumer uses them when present and central differences otherwise.

```cpp
// Damped pendulum about the upright, θ from vertical: θ̈ = (g/l)·sin θ − c·θ̇ + b·u
struct Pendulum {
    double g_over_l = 9.81, c = 0.5, b = 1.0;
    ColVec<2> operator()(const ColVec<2>& x, const ColVec<1>& u) const {
        return {x[1], (g_over_l * damp::sin(x[0])) - (c * x[1]) + (b * u[0])};
    }
    DynamicsJacobian<2, 1> jacobian(const ColVec<2>& x, const ColVec<1>&) const { // optional
        return {.A = {{0.0, 1.0}, {g_over_l * damp::cos(x[0]), -c}}, .B = {{0.0}, {b}}};
    }
};
static_assert(AnalyticDynamics<Pendulum, 2, 1, double>);
```

## Measurement

Models a nonlinear measurement, y = h(x, u): a callable returning y as a `ColVec`<NY, T>.

The sensor model of `design::linearize` (C and D) and of the EKF and UKF measurement updates. A model may provide its Jacobians through a member jacobian(x, u) returning `MeasurementJacobian` {C = ∂h/∂x, D = ∂h/∂u} (`AnalyticMeasurement`); otherwise the consumers take central differences.

## AnalyticDynamics

Provides a Dynamics' own Jacobians: f.jacobian(x, u) → `DynamicsJacobian`.

A model whose jacobian(x, u) returns anything else is a compile error in the consumers, not a silent fall-back to central differences.

## DiscreteDynamics

Models discrete-time nonlinear dynamics, xₖ₊₁ = f(xₖ, uₖ): a Dynamics whose member `sample_time()` gives the period of one step.

The call is that of a Dynamics, and the member says which the model is. `ExtendedKalmanFilter` and `UnscentedKalmanFilter` take such a model as it is, one evaluation per `predict`, with the period it gives and a process noise that is a covariance per step. Its jacobian(x, u), if it has one, returns `DynamicsJacobian` {A = ∂f/∂x, B = ∂f/∂u} of the step. `design::linearize`, `design::trim`, and the `sim::simulate`* plants take a continuous model only, and refuse a discrete one at compile time. A lambda gets the member from `DiscreteModel`: `DiscreteModel{f, kTs}`.

## PatternMeasurement

Returns C = ∂h/∂x from a Measurement's jacobian(x, u) as an NY × NX `PatternMatrix`, its zeros and ones known at compile time and the other entries computed at (x, u), or as a `ConstMatrix`.

The EKF's update then has no term for a zero and no multiply for a one. A consumer that needs D = ∂h/∂u (`design::linearize`) takes it by central differences.

## AnalyticMeasurement

Provides a Measurement's own Jacobians: h.jacobian(x, u) → `MeasurementJacobian`.

## ResidualMeasurement

Forms a Measurement's own innovation: h.residual(y, `y_hat`) → the reading's y less the predicted `y_hat`, as a `ColVec`<NY, T>.

For a reading that wraps, a heading or a bearing, where y − ŷ near ±π is off by 2π. The `ExtendedKalmanFilter` and `UnscentedKalmanFilter` updates take the innovation from it, and the UKF takes the differences of its sigma points' images from it too. Without the member they subtract.

```cpp
struct Bearing {
    constexpr ColVec<1, float> operator()(const ColVec<2, float>& x, const ColVec<1, float>&) const {
        return {damp::atan2(x[1], x[0])};
    }

constexpr ColVec<1, float> residual(const ColVec<1, float>& y, const ColVec<1, float>& y_hat) const {
        return {wrap_pi(y[0] - y_hat[0])};
    }
};
```

## DynamicsJacobian

Analytic Jacobians of a Dynamics model at (x, u), returned by its jacobian(x, u).

| Field | Type | Meaning |
| --- | --- | --- |
| `A` | `Matrix<NX, NX, T>` | ∂f/∂x. |
| `B` | `Matrix<NX, NU, T>` | ∂f/∂u. |

## MeasurementJacobian

Analytic Jacobians of a Measurement model at (x, u), returned by its jacobian(x, u).

| Field | Type | Meaning |
| --- | --- | --- |
| `C` | `Matrix<NY, NX, T>` | ∂h/∂x. |
| `D` | `Matrix<NY, NU, T>` | ∂h/∂u. |

## DiscreteModel

Marks a model as discrete, xₖ₊₁ = f(xₖ, uₖ), with the period of one step.

A model is discrete when it has a member `sample_time()` (`DiscreteDynamics`). A struct can declare one itself; `DiscreteModel` gives it to a lambda, or to a struct that does not hold its period, and passes the model's jacobian(x, u) through when it has one.

```cpp
// a model identified in discrete time, at 1 kHz
constexpr auto f = [](const ColVec<2, float>& x, const ColVec<1, float>& u) {
    return ColVec{x[0] + (kTs * x[1]), (0.98F * x[1]) + (0.02F * u[0])};
};
static constinit ExtendedKalmanFilter ekf{DiscreteModel{f, kTs}, {.Q = Qd}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}};
```

## FrictionSpec

Sets the parameters of a friction model, shared by `stribeck_force` and `LuGre`.

Use one set of units throughout: force and speed (N, m/s) for a linear axis, torque and speed (N·m and rad/s or turns/s) for a rotary one. `design::fit_friction` finds the first four from measurements.

| Field | Type | Meaning |
| --- | --- | --- |
| `Fc` | `T` | Coulomb level: the sliding friction away from zero speed, ≥ 0 (default 0). |
| `Fs` | `T` | Breakaway level: the friction at which sliding starts, ≥ Fc (default 0). |
| `vs` | `T` | Stribeck speed: the speed over which the level falls from Fs to Fc, > 0 (default 1). |
| `Fv` | `T` | Viscous coefficient σ₂: force per unit of speed, ≥ 0 (default 0). |
| `sigma0` | `T` | Bristle stiffness σ₀: presliding force per unit of displacement, ≥ 0 (default 0). |
| `sigma1` | `T` | Bristle damping σ₁: force per unit of the bristles' speed, ≥ 0 (default 0). |
| `vd` | `T` | Speed over which σ₁ fades, as σ₁·e^{−(v/vd)²}, which keeps the model passive; ≤ 0 (default 0) keeps σ₁ constant. |

- `valid();`: Returns true for parameters a contact can have: finite, none negative, vs above 0, the breakaway level no lower than the sliding one, and a sliding level above 0 where there is a breakaway level.

```cpp
constexpr bool valid() const;
```

- `as<U>();`: The same parameters in another scalar.

```cpp
template<typename U>
constexpr FrictionSpec<U> as() const;
```

## Functions

- `stribeck_level(p, v);`: Returns the Stribeck level g(v) = Fc + (Fs − Fc)·exp(−(v/vs)²), the sliding friction's magnitude at speed `v`.

```cpp
template<typename T>
constexpr T stribeck_level(const FrictionSpec<T>& p, T v);
```

- `stribeck_force(p, v, v_smooth);`: Returns the steady sliding friction at speed `v`: g(v)·sign(v) + Fv·v.

```cpp
template<typename T>
constexpr T stribeck_force(const FrictionSpec<T>& p, T v, T v_smooth = T{0});
```

With `v_smooth` > 0 the sign is `smooth_sign`(v, `v_smooth`): exact outside ±`v_smooth`, C² through zero. Use the smoothing only when the curve itself drives an actuator; `LuGre` needs none.

## References

- "A New Model for Control of Systems with Friction" (Canudas de Wit, Olsson, Åström, Lischinsky, 1995), IEEE TAC 40(3), doi:10.1109/9.376053
- "Friction Models and Friction Compensation" (Olsson, Åström, Canudas de Wit, Gäfvert, Lischinsky, 1998), Eur. J. Control 4(3), §3.6 (velocity-dependent σ₁ for passivity)
