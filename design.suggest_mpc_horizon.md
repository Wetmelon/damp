# design::suggest_mpc_horizon

Suggests the prediction and control horizons, `NP` and `NC`, of a `design::mpc`.

Header <damp/controllers/mpc.hpp>, Category Model predictive control

## Overview

The prediction horizon covers the settling time, and the control horizon is 20% of it. More moves than that change the first move little, and make the QP larger. A `HoldSteps` spreads fewer moves over the same horizon. A very large `NP` means that `Ts` is shorter than the plant needs: consider a slower tick.

## Example

```cpp
constexpr double kTs = 0.01;
constexpr auto   h = design::suggest_mpc_horizon(0.5, kTs); // 0.5 s: NP = 50, NC = 10
static_assert(h.success);
constexpr auto kMpc = design::mpc<h.prediction_horizon, h.control_horizon>(sys, design::MPCCost{});
```

## Description

- `design::suggest_mpc_horizon(settling_time, Ts);`: Suggests an MPC's horizons from the settling time you want of the closed loop.

```cpp
template<typename T>
constexpr MPCHorizonSuggestion<T> design::suggest_mpc_horizon(T settling_time, T Ts);
```

This form takes the settling time. It is the one for a plant with no settling time of its own, such as a double integrator or an unstable plant.

- `design::suggest_mpc_horizon(sys, settle_time_constants);`: Suggests an MPC's horizons from the slowest stable time constant of a discrete plant.

```cpp
template<StateSpaceModel Sys>
constexpr MPCHorizonSuggestion<Sys::scalar> design::suggest_mpc_horizon(
    const Sys& sys,
    Sys::scalar settle_time_constants = 4);
```

This form reads the settling time off the plant: `settle_time_constants` times its slowest stable time constant, plus its dead time. The dead time is the steps before the move of every input has reached an output, the delay states of an input delay included. An MPC with a `TerminalCost` needs a horizon that covers it.

A plant with no strictly stable pole has no settling time to read, such as a chain of integrators or a plant whose poles are all unstable. The suggestion then fails: give the settling time you want instead.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `settling_time` | `T` | Settling time the closed loop should reach [s], finite and positive. |
| `sys` | `StateSpace` | Discrete plant. |
| `Ts` | `T` | Sample period of the controller [s], finite and positive. |
| `settle_time_constants` | the model's scalar | Time constants in the settling time. The default, 4, is settling to about 2%. |

## Output arguments

An `MPCHorizonSuggestion`. Its `success` is false when an argument is not finite and positive, or when `settling_time / Ts` is too large for a `size_t`.

- `MPCHorizonSuggestion`: Holds the horizons `suggest_mpc_horizon` suggests for an MPC.

`NP` and `NC` are template arguments of `design::mpc`, so they are read once, at compile time, from a `constexpr` suggestion:

```cpp
constexpr auto h = design::suggest_mpc_horizon(sys);
static_assert(h.success);
constexpr auto kMpc = design::mpc<h.prediction_horizon, h.control_horizon>(sys, design::MPCCost{});
```

| Member | Meaning |
| --- | --- |
| `prediction_horizon` | Suggested prediction horizon NP [steps], at least 2. |
| `control_horizon` | Suggested control horizon NC [moves], at least 2. |
| `time_constant` | Slowest stable time constant τ of the plant [s]; 0 from a settling time you give. |
| `settling_time` | Settling time the prediction horizon covers [s], the plant's dead time included. |
| `success` | True when there is a suggestion; false leaves both horizons at 0. |

## Algorithm

$$
NP = \max\!\left(\left\lceil \frac{t_s}{T_s} \right\rceil,\, 2\right),\qquad
   NC = \max\!\left(\left\lceil \frac{NP}{5} \right\rceil,\, 2\right) .
$$

A pole $\lambda$ of $A$ has the time constant $\tau = -T_s / \ln|\lambda|$. Poles at the origin, on the unit circle, and outside it are left out, and so is a cluster of computed poles that rounding has moved off $z = 1$.

## Compare with MATLAB®

Compare with MATLAB®'s Model Predictive Control Toolbox™ guidelines for choosing `p` and `m`.
