# design::nmpc

Designs a model predictive controller for a plant that one linear model does not describe, such as a pendulum that swings up, a vehicle, or a quadrotor that flips.

Header <damp/controllers/nmpc.hpp>, Category Model predictive control

## Overview

On each tick the law predicts the plant over the next NP periods from its equations $\dot x = f(x, u)$, and finds the inputs that bring it to its reference at the least cost without passing a limit. It applies the first of them.

## Example

```cpp
// A cart with a pendulum on it: x = [position, speed, angle from upright, its rate], u = the force [N]
struct CartPole {
    template<typename T>
    constexpr ColVec<4, T> operator()(const ColVec<4, T>& x, const ColVec<1, T>& u) const {
        constexpr T M{0.5}, l{0.3}, g{9.81}, m = static_cast<T>(0.2);
        const auto [s, c] = damp::sincos(x[2]);
        const T per_mass = T{1} / (M + (m * s * s));
        const T a = (u[0] + (m * s * ((l * x[3] * x[3]) - (g * c)))) * per_mass;
        return {x[1], a, x[3], ((g * s) - (a * c)) / l};
    }
};
constexpr double kTs = 0.03;
constexpr auto   kSwingUp = design::nmpc<40>( // 1.2 s ahead
    CartPole{}, kTs, design::LQRCost{.Q = diag(5.0, 0.1, 10.0, 0.1), .R = 0.05}, design::OperatingPoint{.x = {0.0, 0.0, 0.0, 0.0}, .u = 0.0},
    design::ActuatorLimits{.lower = -5.0, .upper = 5.0}, design::StateLimits{.states = {0}, .lower = -0.5, .upper = 0.5});

static constinit Law<kSwingUp, float> law;
// each tick, from the measured or the estimated state: u = law.step(x);
```

## Description

- `design::nmpc<NP>(model, Ts, cost, opts...);`: Designs a nonlinear MPC, which plans ahead on the plant's nonlinear equations, inside its limits, on every tick.

```cpp
template<size_t NP, typename F, typename TTs, typename Cost, typename... Opts>
constexpr auto design::nmpc(F model, TTs Ts, const Cost& cost, const Opts&... opts);
```

Its cost is an LQR's. Near the operating point, and while no limit is active, the law is `design::state_feedback`'s with the same cost. Give it the model, the sample time, that cost, the point to bring the plant to, and the limits.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `NP` | template argument, `size_t` | Prediction horizon [steps]. NP·Ts is how far ahead the law sees: long enough for the whole maneuver, or for its next part. |
| `model` | `F` | The plant's equations ẋ = f(x, u): a struct with a `constexpr` call operator, or a lambda. The tick calls it in its own scalar, so its call operator is a template, or it has an `as<U>()`. With a `jacobian(x, u)` of its own, a `DynamicsJacobian`, the tick takes no differences. |
| `Ts` | `TTs` | Sample time [s]. The input is held over each period. |
| `cost` | `LQRCost` or `BrysonWeights` | The cost, as `design::state_feedback` takes it: an `LQRCost`, with the weights of the integral of xᵀQx + uᵀRu about the reference, or `BrysonWeights`. |
| `opts` | `Opts...` | The `OperatingPoint` that the law brings the plant to, which every design needs, and the other options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits

- `ActuatorLimits`: Bounds the command u, per input.

#### On design::nmpc

Hold all along the plan, and on every command.

Read more about ActuatorLimits →

- `ActuatorRateLimits`: Bounds how fast the command moves, its slew rate, per input, in the input's units per second.

#### On design::nmpc

The same, on the command's rate.

Read more about ActuatorRateLimits →

- `StateLimits`: Keeps the listed states inside limits: in the plan of an MPC, in the window of an MHE, and through the state's reference on an LQ law.

#### On design::nmpc

Hold all along the plan. They are soft by default: see `.softness`.

Read more about StateLimits →

### Plant

- `OperatingPoint`: Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about.

#### On design::nmpc

A point where the plant can rest, in `.x` and `.u`. The law's reference where a tick gives none, and where the cost of the plan's end is computed.

Read more about OperatingPoint →

- `RestTolerance`: Widens what a design accepts as rest: the drift |ẋᵢ| allowed per state, and the error allowed per output from 0 or from a trim's target.

#### On design::nmpc

For a model that does not come to rest at the point within rounding.

Read more about RestTolerance →

### More

- `QPIterations`: Caps the QP solver's iterations per tick, an iteration limit that bounds the tick's time.

#### On design::nmpc

4 for each of the plan's NP·NU inputs when left out. A tick that runs out applies the best plan that it has, inside the limits on the command.

Read more about QPIterations →

## Output arguments

The design, a `NMPCResult`. `Law<kRes, T>` and NMPC run it.

| Member | Meaning |
| --- | --- |
| `model` | The model ẋ = f(x, u). |
| `cost` | The cost of one step, the integral of the design's over a period at the operating point. |
| `terminal` | The cost of the plan's end, xᵀPx: what the LQR at the operating point pays from there on. |
| `K` | That LQR's gain, which the law has near the point while no limit is active. |
| `operating_point` | The point that the law brings the plant to, where it is given no reference. |
| `limits` | The limits. |
| `limited_states` | The states that the `StateLimits` lists. |
| `softness` | How readily each of their ends gives way. |
| `Ts` | Sample time [s]. |
| `max_iterations` | The QP's iterations per tick, at most. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the design failed. |

#### Functions

- `as<U>();`: Returns the design in another scalar, with its model where that has an `as<U>()`.

```cpp
template<typename U>
constexpr auto as() const;
```

The result runs as `NMPC`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `not_at_rest` | The model moves at the operating point. |
| `bad_weights` | A weight that is not symmetric and positive semidefinite, or a cost that leaves an input free. |
| `not_stabilizable` | The model at the operating point has an unstable mode that the input does not reach. |
| `bad_index_lists` | A state that the model does not have, or one listed twice. |
| `invalid_parameter` | A limit that is not a box, a `.softness` that is negative, or no iterations. |
| `invalid_sample_time` | A `Ts` that is not finite and positive. |

## Algorithm

A tick takes one Newton step of sequential quadratic programming, the real-time iteration of Diehl, Bock, and Schlöder. The plan of the last tick, moved on by a period, is the guess. The Jacobians of the model's step, one step of the classical Runge-Kutta method a period, are taken along it. They give a linear time-varying system for the correction of the plan.

The correction is found in two parts. A Riccati recursion back along the plan gives the answer without the limits, a feedback $\delta u_k = -K_k\,\delta x_k - \kappa_k$ around the plan. What the limits add to it is the QP

$$
\min_w\; \tfrac12 \lVert w \rVert^2 \quad \text{s.t. the limits at } \delta u_k = -K_k\,\delta x_k - \kappa_k + L_k^{-\top} w_k ,
$$

with $L_k$ the Cholesky factor of the recursion's $R + B_k^\top P_{k+1} B_k$. Its Hessian is the identity, and its rows come from the closed loop, which is stable. So the tick keeps its digits in `float` on an unstable plant and over a long horizon, where the Hessian of a QP on the inputs themselves loses them: it grows with the square of what the plant's fastest mode does over the horizon. While no limit is active, $w = 0$ and the QP takes no iteration.

The new plan is then what the model itself does under that feedback, with each input inside its limits. So every plan is a motion of the model. Where the whole step would cost more than the last plan does when it goes on, a half, a quarter, or an eighth of it is taken, or none. So the cost of the plan goes down from tick to tick, and the work of a tick stays bounded. Of 100 cart-poles at random states, this brings every one upright. A Newton step without the two brings about half of them, as its plan runs away from what the equations can do.

Note

It finds a plan near the last one, not the best of all. Where two ways around lead to the reference, such as left and right of an obstacle, the first tick's plan decides, and it may stay on the longer one. Check a maneuver in simulation from every start that matters. The first plan starts from what the plant does under the LQR of the operating point, with its command inside the limits.

Note

Leave the actuators something to spare. A plan that takes all that they have leaves nothing for what the model leaves out, such as a friction, and a maneuver that only just works on the model may then fail each time.

## Compare with MATLAB®

Compare with MATLAB®'s nlmpc and with acados' SQP_RTI.

## References

- "A real-time iteration scheme for nonlinear optimization in optimal feedback control" (Diehl, Bock & Schlöder, 2005), SIAM J. Control Optim. 43(5), https://doi.org/10.1137/S0363012902400713
- "A Family of Iterative Gauss-Newton Shooting Methods for Nonlinear Optimal Control" (Giftthaler, Neunert, Stäuble, Buchli & Diehl, 2018), IEEE/RSJ IROS: the new plan from the model under the feedback

## See also

- `design::mpc`, for a linear model

## Examples

swing_up

A cart swings its pendulum up and balances it, on a track too short to do it in one go: one nonlinear MPC for both
