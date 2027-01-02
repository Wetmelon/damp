# design::trim

Finds the state and input at which a nonlinear model rests, as an operating point to linearize it about.

Header <damp/design/trim.hpp>, Category Nonlinear models

## Overview

The model is $\dot x = f(x, u),\; y = h(x, u)$, in continuous time. You fix some states and inputs and give some outputs a target, and the trim solves for the other states and inputs. It returns a `TrimResult`: test its `success`, then pass its `operating_point` to `design::linearize`.

## Example

```cpp
// A pendulum, θ from straight down: x = [θ, ω], u = torque [N·m]
constexpr double kGL = 9.81;     // [1/s²] g/ℓ
constexpr double kDamping = 0.2; // [1/s]
constexpr double kInertia = 0.5; // [kg·m²]
constexpr auto   pendulum = [](const ColVec<2>& x, const ColVec<1>& u) {
    return ColVec{x[1], (-kGL * damp::sin(x[0])) - (kDamping * x[1]) + (u[0] / kInertia)};
};

// Held still at 0.5 rad: θ fixed, ω and the torque found (τ = I·(g/ℓ)·sin θ)
constexpr auto held = design::trim(pendulum, design::OperatingPoint{.x = {0.5, 0.0}}, design::FixedStates{0});
static_assert(held.success); // the linearization does not carry the trim's status: test it here
constexpr auto lin = design::linearize(pendulum, held.operating_point);
```

## Description

- `design::trim(dynamics, output, opts...);`: Finds an operating point `(x, u)` of a nonlinear model where `ẋ = f(x, u)` equals 0 (or a given `StateDerivative`) while holding fixed states, fixed inputs, and output targets.

```cpp
template<typename F, typename H, typename... Opts>
constexpr auto design::trim(const F& dynamics, const H& output, const Opts&... opts);
```

The system must be square: as many free entries as equations $r = [f(x, u) - \dot x;\; y_i - \text{target}_i] = 0$. So the fixed states, the fixed inputs, and the outputs held at a target must together number the model's inputs. Any other count does not compile. To hold an output at a target, give the measurement after the model and the target in the point's `.y`: `design::trim(plant, sensor, design::OperatingPoint{.x = {}, .u = {}, .y = {60.0}})` finds the input and the state that read 60 there.

The answer is certified: each equation must hold to the rounding of its terms, or to the `RestTolerance` entry for it. Otherwise the status is `not_converged`, and `operating_point` holds the last iterate. The search may have ended in a local minimum that is not a root, because the model has no equilibrium where you asked or the guess was too far from it. Or the model's evaluation rounds by more than the size of its terms (large constants that cancel, a state carried on a large offset). A `RestTolerance` is for that second case.

The trim finds one point, the one the search reaches from the guess. A model with several, such as a pendulum that hangs or stands upright, gives the one near the guess. The trim does not bound the entries. As in `design::linearize`, use units in which small coordinates are of order 1, because the scale of each entry has a floor of one unit.

The point of a trim that converged with `ẋ = 0` is at rest: `LinearizationResult::at_rest()` allows twice the bound of the trim's certificate, and reads a `RestTolerance` as given, so give `design::linearize` the one the trim took. Two points are not at rest, and a design that builds a law or a filter about one refuses its linearization with `DesignStatus::not_at_rest`: the last iterate of a trim that did not converge, and the point of a trim with a `StateDerivative`. The linearization does not carry the trim's status, so test the trim's own `success` first.

- `design::trim(dynamics, opts...);`: Finds an operating point `(x, u)` of nonlinear dynamics where `ẋ = f(x, u)` equals 0 (or a given `StateDerivative`), with no output targets.

```cpp
template<typename F, typename... Opts>
constexpr auto design::trim(const F& dynamics, const Opts&... opts);
```

Takes the options of `trim(dynamics, output, opts...)` except `TrackedOutputs` and an `OperatingPoint` with a `.y`, which need the measurement. The fixed states and inputs together number the model's inputs. The result's `operating_point` has no `.y`.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `dynamics` | `F` | Continuous nonlinear dynamics ẋ = f(x, u) (`Dynamics`). |
| `output` | `H` | Nonlinear measurement map y = h(x, u) (`Measurement`), whose outputs `.y` holds. |
| `opts` | `Opts...` | `trim(dynamics, output, opts...)`: Trailing options, under Options (`OperatingPoint`, `FixedStates`, `FixedInputs`, `TrackedOutputs`, `StateDerivative`, `JacobianStep`, `RestTolerance`). `trim(dynamics, opts...)`: Trailing options, under Options (`OperatingPoint`, `FixedStates`, `FixedInputs`, `StateDerivative`, `JacobianStep`, `RestTolerance`). |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Tracking

- `TrackedOutputs`: Makes a controller follow a reference `y_ref` without integral action, or picks which outputs follow it.

#### On design::trim

The outputs held at their `.y` targets.

Read more about TrackedOutputs →

### Plant

- `OperatingPoint`: Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about.

#### On design::trim

The values of the fixed entries, the initial guess for the free ones, and in `.y` the output targets. With a `.y` every output is held at its target, or only those a `TrackedOutputs` lists. A field left out is 0, and without an `OperatingPoint` the guess is the origin.

Read more about OperatingPoint →

- `FixedStates`: Holds the listed states at their `OperatingPoint` values during a trim, as in `FixedStates{0, 2}`.
Read more about FixedStates →

- `FixedInputs`: Holds the listed inputs at their `OperatingPoint` values during a trim, as in `FixedInputs{0}`.
Read more about FixedInputs →

- `StateDerivative`: Gives the state derivative ẋ that a trim solves for, such as a steady climb or a constant drift, in place of rest (ẋ = 0).
Read more about StateDerivative →

- `JacobianStep`: Sets the relative step of the central differences that `design::linearize` and `design::trim` take for a Jacobian.
Read more about JacobianStep →

- `RestTolerance`: Widens what a design accepts as rest: the drift |ẋᵢ| allowed per state, and the error allowed per output from 0 or from a trim's target.

#### On design::trim

Widens the certificate, with `.drift` for each ẋ equation and `.output` for each output held, against its target. It does not end the search, which still goes on to the residual's rounding, so the point is as near the root as the model resolves. An equation can stall inside its tolerance, for example on a quantized output whose steps pull every iteration their way. The trim then holds that equation, to first order, and drives the others to their rounding. Give `design::linearize` the same tolerance, and the certified point passes `at_rest()`.

Read more about RestTolerance →

## Output arguments

Trim result (`TrimResult`) holding the solved `operating_point` (x, u, and y = h(x, u)), iteration count, and status.

| Member | Meaning |
| --- | --- |
| `operating_point` | x and u found, and y = h(x, u) there (no y without h); the last iterate where the status is `not_converged`. |
| `iterations` | Number of Levenberg–Marquardt iterations performed. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason trimming failed. |

#### Functions

- `as<U>();`: The same result in the scalar `U`.

```cpp
template<typename U>
constexpr TrimResult<NX, NU, NY, U> as() const;
```

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | An entry of the guess, the targets, or the `StateDerivative` is not finite, the `JacobianStep` is not finite and positive, or an entry of the `RestTolerance` is negative or not finite. |
| `non_finite_model` | The model or its Jacobian is not finite at the guess. |
| `bad_index_lists` | An index of `FixedStates`, `FixedInputs`, or `TrackedOutputs` is out of range or listed twice. |
| `not_converged` | The residual of an equation is past the certificate's bound (Algorithm). |

## Algorithm

Levenberg–Marquardt on the free entries of `x` and `u`, scaled. Each step solves the damped least-squares system $[W J;\; \mu D]\,\delta = [-W r;\; 0]$ by Householder QR, without forming $J^\top J$. A step is taken when it lowers $\|W r\|$, and $\mu$ is then divided by 4. Otherwise $\mu$ is multiplied by 4. `J` comes from the model's `jacobian(x, u)` when it has one, else from central differences. `W` scales each equation by the size of its terms $s_i$ at the current point, so equations in different units count alike. `D` scales each unknown by the largest norm of its column so far (Moré), so the step does not depend on the unknowns' units. The search stops when the residual reaches the rounding of its terms, when a step is below the rounding of the entries, when no step lowers $\|W r\|$ ($\mu^2 > 1/\varepsilon$), or after 100 steps.

The certificate then holds each equation to

$$
|r_i| \le \max\bigl(64(N_X + N_U)\,\varepsilon\,s_i,\; \text{tol}_i\bigr), \qquad
   s_i = \sum_j |\partial r_i/\partial v_j|\max(|v_j|, 1) + |\text{target}_i|,
$$

with $v = [x; u]$. $s_i$ is the size of the terms that form the equation, and $\text{tol}_i$ is the `RestTolerance` entry for it, 0 without one.

## Compare with MATLAB®

Compare with MATLAB®'s `findop` with `operspec` (Simulink Control Design®) and python-control's `find_operating_point`: `FixedStates` and `FixedInputs` correspond to `Known` flags, and `OperatingPoint::y` and `TrackedOutputs` to output specifications. Both stop on their solvers' tolerances. Damp's search goes on to the residual's rounding, and a certificate then decides, which a `RestTolerance` widens.

## References

- "An Algorithm for Least-Squares Estimation of Nonlinear Parameters" (Marquardt, 1963), SIAM J. Appl. Math. 11(2): the damped step and the rule for its damping, μ below
- "The Levenberg-Marquardt Algorithm: Implementation and Theory" (Moré, 1978), Lecture Notes in Mathematics 630: the scaling D and the step by QR of [J; μ·D]
- "Numerical Methods for Unconstrained Optimization and Nonlinear Equations" (Dennis & Schnabel, 1983), §7.2: stopping on the residual and on the step

## Examples

pendulum

Pendulum LQR — the model, the design at any angle the pendulum can be held at, and the law the firmware deploys
