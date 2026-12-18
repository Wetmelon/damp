# design::linearize

Linearizes a nonlinear model about an operating point, to give a design its linear plant. The model is $\dot x = f(x, u),\; y = h(x, u)$, in continuous time. You can pass the returned `LinearizationResult` to a controller or observer design as its plant, which keeps its operating point, or convert it to a plain `StateSpace` with `to_state_space()`.

Header <damp/design/linearization.hpp>, Category Models

## Description

- `design::linearize(dynamics, output, opts...);`: Linearizes a nonlinear `Dynamics` and `Measurement` model about an operating point to obtain continuous Jacobians A, B, C, and D.

```cpp
template<typename F, typename H, typename... Opts>
    requires(!detail::design_option<H>)
constexpr auto design::linearize(const F& dynamics, const H& output, const Opts&... opts);
```

```cpp
constexpr auto upright = design::linearize(cart_pole, encoders);                          // at the origin
constexpr auto tilted = design::linearize(cart_pole, encoders, design::OperatingPoint{.x = {0.0, 0.0, 0.1, 0.0}, .u = {0.98}});
constexpr auto plant = upright.to_state_space();
```

An `OperatingPoint` option gives the `x` and `u` to linearize at, and a field left out is 0. The result's point holds `y = h(x, u)`, so a `.y` you give is not read, and one of another size than h's output does not compile.

Without an `OperatingPoint`, the model is linearized at the origin and the result is about no point: the law designed on it holds no point and pays nothing for one. If `h(0, 0)` is not 0, that law would not subtract the offset, so its design refuses with `DesignStatus::output_offset` (`LinearizationResult::reads_zero`). Pass `OperatingPoint{}` to linearize at the origin and subtract `h(0, 0)`.

The numbers of states and inputs come from the `OperatingPoint` where it gives them, else from the model's parameter types: a plain function, or a struct or lambda with one `operator()` that is not a template. A generic model without a point does not compile. The number of outputs comes from what `h` returns. The scalar is the model's, or the point's for a generic model, and a point in another scalar is converted.

Use units in which the coordinates are of order 1 at the operating point, or give the model an analytic `jacobian(x, u)`. The central-difference step is never smaller than it is for a coordinate of one unit. A much smaller coordinate, such as a gap of a few millimetres in metres, can be stepped by more than its own size, and its column of the Jacobian is then wrong. This happens most in `float`, where the relative step is 4.9e-3.

The point need not be an equilibrium. `linearize` succeeds wherever the model is finite, and keeps $\dot x = f(x, u)$ there in `LinearizationResult::drift`. A design that builds a law or a filter about the point treats it as a rest point, and refuses one that is not (`LinearizationResult::at_rest`) with `DesignStatus::not_at_rest`. Otherwise a pendulum linearized at 0.5 rad with no torque would get an LQR that commands 0 there, and would fall. `design::trim` finds a point at rest. A trim that did not converge, or one solved for a `StateDerivative`, gives a point that is not. If terms of the model cancel at the point and round past the bound of that test, state the drift that counts as rest with a `RestTolerance`.

- `design::linearize(dynamics, opts...);`: Linearizes nonlinear dynamics with identity full-state measurement y = x (C = I, D = 0).

```cpp
template<typename F, typename... Opts>
    requires detail::starts_with_option<Opts...>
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

- `JacobianStep`: Sets the relative perturbation step for central-difference Jacobians in `design::linearize` and `design::trim`: hᵢ = ε·max(|pᵢ|, 1).
Read more about JacobianStep →

- `RestTolerance`: Widens what a design accepts as rest: the drift |ẋᵢ| allowed per state, and the error allowed per output from 0 or from a trim's target.

#### On design::linearize

The result keeps it (`LinearizationResult::rest_tolerance`), and `at_rest()` and `reads_zero()` read it, so every design on the result makes the same decision. Only `reads_zero()` reads its `.output`, and a design asks that only of a linearization without an `OperatingPoint`.

Read more about RestTolerance →

## Output arguments

Linearization result (`LinearizationResult`) holding A, B, C, D, operating point, drift, and status.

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

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | The `JacobianStep` is not finite and positive, an entry of the `RestTolerance` is negative or not finite, or an entry of the `OperatingPoint` is not finite. |
| `bad_weights` | `f(x, u)`, `h(x, u)`, or an entry of a Jacobian is not finite at the point. |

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

workflow_end_to_end

Linearize → LQGI → deploy, end to end — the nonlinear model, its LQGI design at compile time, and the law the firmware deploys
