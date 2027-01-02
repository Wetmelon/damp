# design::linearize

Linearizes a nonlinear model about an operating point, to give a design its linear plant.

Header <damp/design/linearization.hpp>, Category Nonlinear models

## Overview

The model is $\dot x = f(x, u),\; y = h(x, u)$, in continuous time. You can pass the returned `LinearizationResult` to a controller or observer design as its plant, which keeps its operating point, or convert it to a plain `StateSpace` with `to_state_space()`.

## Example

```cpp
// A pendulum, θ from straight down: x = [θ, ω], u = torque [N·m]
constexpr double kTs = 0.01;     // [s]
constexpr double kGL = 9.81;     // [1/s²] g/ℓ
constexpr double kDamping = 0.2; // [1/s]
constexpr double kInertia = 0.5; // [kg·m²]
constexpr auto   pendulum = [](const ColVec<2>& x, const ColVec<1>& u) {
    return ColVec{x[1], (-kGL * damp::sin(x[0])) - (kDamping * x[1]) + (u[0] / kInertia)};
};

// At the origin, hanging still: about no point, y = x
constexpr auto hanging = design::linearize(pendulum);
constexpr auto poles = mat::eigenvalues(hanging.to_state_space().A); // −0.1 ± 3.13j

// Held at 0.5 rad by the torque that balances gravity there: a law about that point
constexpr double kHold = kInertia * kGL * damp::sin(0.5); // I·(g/ℓ)·sin 0.5 [N·m]
constexpr auto   tilted = design::linearize(pendulum, design::OperatingPoint{.x = {0.5, 0.0}, .u = {kHold}});
constexpr auto   res = design::state_feedback(tilted, kTs, design::BrysonWeights{.x_max = {0.05, 0.5}, .u_max = {2.0}});
```

## Description

- `design::linearize(dynamics, output, opts...);`: Linearizes a nonlinear `Dynamics` and `Measurement` model about an operating point to obtain continuous Jacobians A, B, C, and D.

```cpp
template<typename F, typename H, typename... Opts>
constexpr auto design::linearize(const F& dynamics, const H& output, const Opts&... opts);
```

A model is a lambda, a function, or a struct whose `operator()(x, u)` returns ẋ as a `ColVec`:

An `OperatingPoint` option gives the `x` and `u` to linearize at, and a field left out is 0. The result's point holds `y = h(x, u)`, so a `.y` you give is not read, and one of another size than h's output does not compile.

Without an `OperatingPoint`, the model is linearized at the origin and the result is about no point: the law designed on it holds no point and pays nothing for one. If `h(0, 0)` is not 0, that law would not subtract the offset, so its design refuses with `DesignStatus::output_offset` (`LinearizationResult::reads_zero`). Pass `OperatingPoint{}` to linearize at the origin and subtract `h(0, 0)`.

The numbers of states and inputs come from the `OperatingPoint` where it gives them, else from the model's parameter types: a plain function, or a struct or lambda with one `operator()` that is not a template. A generic model without a point does not compile. The number of outputs comes from what `h` returns. The scalar is the model's, or the point's for a generic model, and a point in another scalar is converted.

Use units in which the coordinates are of order 1 at the operating point, or give the model an analytic `jacobian(x, u)`. The central-difference step is never smaller than it is for a coordinate of one unit. A much smaller coordinate, such as a gap of a few millimetres in metres, can be stepped by more than its own size, and its column of the Jacobian is then wrong. This happens most in `float`, where the relative step is 4.9e-3.

The point need not be an equilibrium. `linearize` succeeds wherever the model is finite, and keeps $\dot x = f(x, u)$ there in `LinearizationResult::drift`. A design that builds a law or a filter about the point treats it as a rest point, and refuses one that is not (`LinearizationResult::at_rest`) with `DesignStatus::not_at_rest`. Otherwise a pendulum linearized at 0.5 rad with no torque would get an LQR that commands 0 there, and would fall. `design::trim` finds a point at rest. A trim that did not converge, or one solved for a `StateDerivative`, gives a point that is not. If terms of the model cancel at the point and round past the bound of that test, state the drift that counts as rest with a `RestTolerance`.

- `design::linearize(dynamics, opts...);`: Linearizes nonlinear dynamics with identity full-state measurement y = x (C = I, D = 0).

```cpp
template<typename F, typename... Opts>
constexpr auto design::linearize(const F& dynamics, const Opts&... opts);
```

Takes the options of `linearize(dynamics, output, opts...)`, for a law on the measured state: `design::linearize(pendulum)` at the origin, or `design::linearize(pendulum, design::OperatingPoint{.x = {0.5, 0.0}, .u = {-4.7}})` at a point.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `dynamics` | `F` | Continuous nonlinear dynamics ẋ = f(x, u) (`Dynamics`). |
| `output` | `H` | Nonlinear measurement map y = h(x, u) (`Measurement`). |
| `opts` | `Opts...` | Trailing options, under Options (`OperatingPoint`, `JacobianStep`, `RestTolerance`). |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Plant

- `OperatingPoint`: Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about.

#### On design::linearize

Where the model is linearized, and the point a design on the result runs about. Left out, the model is linearized at the origin and the result is about no point.

Read more about OperatingPoint →

- `JacobianStep`: Sets the relative step of the central differences that `design::linearize` and `design::trim` take for a Jacobian.
Read more about JacobianStep →

- `RestTolerance`: Widens what a design accepts as rest: the drift |ẋᵢ| allowed per state, and the error allowed per output from 0 or from a trim's target.

#### On design::linearize

The result keeps it (`LinearizationResult::rest_tolerance`), and `at_rest()` and `reads_zero()` read it, so every design on the result makes the same decision. Only `reads_zero()` reads its `.output`, and a design asks that only of a linearization without an `OperatingPoint`.

Read more about RestTolerance →

## Output arguments

Linearization result (`LinearizationResult`) holding A, B, C, D, operating point, drift, and status.

- `LinearizationResult`: Holds the linearization of a nonlinear model about an operating point: the Jacobians A, B, C, and D, the point, the drift ẋ = f(`x_op`, `u_op`), and the status.

Near the operating point the nonlinear model is $\dot x \approx \text{drift} + A(x - x_{op}) + B(u - u_{op})$. A design on the linearization takes the drift for 0: its law holds `x_op` with `u_op`, and its filter predicts no motion there. So a design that builds a law or a filter about the point (`state_feedback`, `observer`, `kalman`, `mpc`, `mhe`, `state_feedforward`, `output_inverse`) refuses a linearization that is not `at_rest()`, with `DesignStatus::not_at_rest`. `design::linearize` itself succeeds at any point. The Jacobians are valid there, and an analysis (poles, a frequency response, the local model of a gain schedule) reads them through `to_state_space()`.

`Parts` records whether an `OperatingPoint` was given (`Holds::point`). Without one, the model is linearized at the origin and the result is about no point: a design on it is the plain design on `to_state_space()`, whose law reads `y` and commands `u` as they are and holds nothing for a point. That design still refuses an origin that is not at rest. It also refuses one whose output `h(0, 0)` is not 0 (`reads_zero()` is false), an offset it would not subtract, with `DesignStatus::output_offset`. `OperatingPoint{}` names the origin as the point, and a design about it subtracts that offset.

The result keeps the `RestTolerance` given to `linearize`, and `at_rest()` and `reads_zero()` read it, so every design on the result makes the same decision. `Parts` is part of the type: hold a result with `auto` or `constexpr auto`, and give a function that takes either kind a template parameter for it, `damp::Holds Parts`.

| Member | Meaning |
| --- | --- |
| `A` | State Jacobian A = ∂f/∂x. |
| `B` | Input Jacobian B = ∂f/∂u. |
| `C` | Output Jacobian C = ∂h/∂x. |
| `D` | Feedthrough Jacobian D = ∂h/∂u. |
| `operating_point` | The point: x, u, and y = h(x, u) there (the origin, without an `OperatingPoint`). |
| `drift` | ẋ = f(x, u) at the point, in x's units per second: 0 at an equilibrium, and what the linear model leaves out anywhere else. |
| `epsilon` | Relative central-difference step (hᵢ = ε·max(\|pᵢ\|, 1)); unused for Jacobians the model supplies. |
| `rest_tolerance` | The `RestTolerance` linearize was given, read by `at_rest()` and `reads_zero()` (a field left out is 0: the rounding bound alone). |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason linearization failed. |

#### Functions

- `as<U>();`: The same linearization in the scalar `U`.

```cpp
template<typename U>
constexpr LinearizationResult<NX, NU, NY, U, Parts> as() const;
```

- `at_rest();`: Returns whether the point is an equilibrium of the model: each |driftᵢ| within the rounding of the terms that form ẋᵢ there, or within the `RestTolerance` linearize was given.

```cpp
constexpr bool at_rest() const;
```

The test is relative to the data, as `design::trim`'s certificate is: |driftᵢ| ≤ 128·(NX + NU)·ε·sᵢ, with sᵢ = Σⱼ |Aᵢⱼ|·max(|xⱼ|, 1) + Σⱼ |Bᵢⱼ|·max(|uⱼ|, 1) the size of the terms of ẋᵢ at the point, in its units, and ε the scalar's. That is twice the bound a trim certifies its answer to, so the point a converged `design::trim` found is at rest, in float as in double, and so is one typed in exactly (the origin of a model with f(0, 0) = 0). A point off an equilibrium by a part in a thousand of its coordinates is not: the model moves there, by drift.

It is a residual scaled by the point's coordinates through the Jacobians, not an estimate of the rounding f made when it was evaluated. The two agree when the terms that cancel at the point depend on x or u, as gravity against a torque or a flow against a level do. Terms that cancel and depend on neither (two constants, or a function saturated there) are not in sᵢ: their rounding can exceed the bound, and a true equilibrium of such a model is refused unless linearize is told how much drift is rest. With a `RestTolerance` the test is |driftᵢ| ≤ max(128·(NX + NU)·ε·sᵢ, `rest_tolerance.drift[i]`): the tolerance is used as given, as trim's certificate uses it, so a point trim certified with the same tolerance is at rest here.

This is a guard against a wrong point, not a certificate of accuracy. In float the bound is about 1e-4 of the terms' size, the scalar's own resolution of them, and a tolerance only widens it: at a point with a large coordinate a drift inside it can matter to the plant, but a law in float cannot resolve it either, and a tighter bound would refuse true equilibria for their rounding. To check finer than float does, linearize the model in double, where the bound is 1e-13 of the terms, and deploy the design in float (`Law<kRes, float>`). An application with a drift limit of its own reads `drift`.

Returns: true at rest; false for a drift past that bound, one that is not finite, or a linearization that did not succeed.

- `reads_zero();`: Returns whether y = h(x, u) at the point is 0 to the rounding of the terms that form it, or within the `RestTolerance` linearize was given: what a design on a linearization about no point needs, since its law reads y as it is.

```cpp
constexpr bool reads_zero() const;
```

Each |yᵢ| ≤ max(128·(NX + NU)·ε·sᵢ, `rest_tolerance.output[i]`), with sᵢ = Σⱼ |Cᵢⱼ|·max(|xⱼ|, 1) + Σⱼ |Dᵢⱼ|·max(|uⱼ|, 1), the bound `at_rest()` holds the drift to. At the origin sᵢ is the row sums of |C| and |D|, so a reading that is 0 there by construction (an encoder, sin θ) passes, and an offset (a bias in h, an accelerometer's g·cos θ) does not. A tolerance is for a reading that is 0 there but rounds past the bound (terms of h that cancel); an offset is the point's, `OperatingPoint{}`.

Returns: true where y is 0 there; false where it is not, or not finite, or where the linearization did not succeed.

- `to_state_space();`: Convert Jacobians into a continuous-time state-space model.

```cpp
constexpr StateSpace<NX, NU, NY, T> to_state_space() const;
```

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | The `JacobianStep` is not finite and positive, an entry of the `RestTolerance` is negative or not finite, or an entry of the `OperatingPoint` is not finite. |
| `non_finite_model` | `f(x, u)`, `h(x, u)`, or an entry of a Jacobian is not finite at the point. |

## Algorithm

The matrices are the Jacobians at the point,

$$
A = \frac{\partial f}{\partial x},\quad B = \frac{\partial f}{\partial u},\quad
   C = \frac{\partial h}{\partial x},\quad D = \frac{\partial h}{\partial u}.
$$

`A` and `B` come from the `jacobian(x, u)` of `dynamics` when it has one, and `C` and `D` from that of `output`. The others are central differences, with the step $h_i = \varepsilon\max(|p_i|, 1)$ on entry $p_i$ of `x` or `u`. The relative step $\varepsilon$ is the `JacobianStep`, or $\sqrt[3]{\varepsilon_{\text{mach}}}$ without one.

## Compare with MATLAB®

Compare with MATLAB®'s `linearize` and `linmod` (`matlab::linmod`) and python-control's `linearize`, which return the Jacobians at any point and drop `f(x_op, u_op)`, and with Drake's `Linearize`, which refuses a point where an entry of ẋ passes one absolute bound for every state (`equilibrium_check_tolerance`, 1e-6 by default). Damp keeps ẋ in the result, and the designs about the point test it against a bound relative to its terms, which a `RestTolerance` widens per state. MATLAB® returns the point's offsets only when asked (`StoreOffsets` of `linearizeOptions`), and python-control's `StateSpace` has none. Damp carries a point you give into the law.

## Examples

cart_pole

Cart-pole LQG — the nonlinear model, its linearization and design at compile time, and the law the firmware deploys

pendulum

Pendulum LQR — the model, the design at any angle the pendulum can be held at, and the law the firmware deploys

scheduled_mpc

Level of a conical tank by an MPC scheduled on the level: a design at each of four levels, each on

workflow_end_to_end

Linearize → LQGI → deploy, end to end — the nonlinear model, its LQGI design at compile time, and the law the firmware deploys
