# CustomDisturbance

Models an unmeasured disturbance with custom coupling matrices B_d (into states) and optional C_d (into measurements).

Header <damp/design/disturbance.hpp>, Kind design::kind::Disturbance, Category Disturbances

## Description

`Bd` (`NX × ND`) is in the plant's time domain: continuous on a continuous plant, where it is discretized with the plant by ZOH, and per step on a discrete one. With an `OutputDelay`, the filter's model is the delayed discretization of `[A, B_d; 0, 0]` read through `[C, C_d]`, so each late reading holds the disturbance as it was when the reading was taken.

`design::state_feedback` and `design::mpc` take this option beside a filter (`KalmanNoise`, `ObserverPoles`, or `ObserverGain`), which is what estimates `d`. Without one it does not compile. `outputs` works as in `InputDisturbance`, alone and beside a `TrackedOutputs` or an `IntegralAction`. It is one of the four models of an unmeasured disturbance, of which a design takes at most one: `InputDisturbance` (a load on each input), `OutputDisturbance` (an offset on each reading), `PlantDisturbance` (the plant's own `G` and `H`), and `CustomDisturbance` (a `B_d` and a `C_d` of your own). `design::kalman`, `design::observer`, and `design::mhe` take it alone, to estimate `d`.

The sizes come from the fields: `CustomDisturbance{.Bd = Bd, .Cd = Cd, .outputs = {0}, .walk = q}`. With `Cd` left out, `d` does not reach the measurements directly ($C_d = 0$). Sizes or a scalar type other than the plant's do not compile. An entry of `Bd` or `Cd` that is not finite is refused with `DesignStatus::non_finite_model`.

`walk` is the random walk of `d`, as in `InputDisturbance`. A scalar walk works in every form. When the only field after `Bd` is a matrix, its shape decides what it is: a square `ND × ND` matrix with `ND ≥ 2` is the walk, and any other shape is `Cd`. A `1 × 1` matrix there is therefore `Cd`, so give the walk of a single disturbance as a scalar. A square `Cd` with `ND ≥ 2` and neither `walk` nor `outputs`, which only a design without a Kalman filter takes, needs the template arguments named. It does not compile otherwise.

## Fields

```cpp
design::CustomDisturbance{.Bd = …, .Cd = …, .outputs = {…}, .walk = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.Bd` | `Matrix<NX, ND, T>` | B_d (NX × ND): how d enters the plant's state update, in the plant's time domain. |
| `.Cd` | `Matrix<NY, ND, T>` | C_d (NY × ND): how d enters the readings directly (left out: zero). |
| `.outputs` | `size_t[NZ]` | Indices of the measured outputs held offset-free, each once (left out: every tracked output). |
| `.walk` | `Matrix<NDW, NDW, T>` | Random walk q of d (ND × ND, positive definite): (units of d)²/s on a continuous plant, per step on a discrete one. A Kalman filter's design does not compile without it. |

## Designs

- `design::kalman`

Without `Ts`: The filter estimates [x; d], with ND integrating disturbances after the plant's state. The plant's process noise enters through G as without one, and the model's `walk` is the covariance of d's random walk per step, so G is blkdiag(G, I) on [x; d]. The readings must detect d, so ND ≤ NY, else it does not compile.

With `Ts`: The process noise is one period of ẋ = Ax + Bu + B_d d + Gw, ḋ = w_d, with the density `noise.Q` on w and the model's `walk`, a density too, on w_d. The discretization (Van Loan) includes the cross terms, as the walk of d moves x within the period. G is then I on [x; d].

- `design::mhe`

Without `Ts`: Makes the estimate offset-free. The model is that of `design::kalman`, with the same checks and messages: each window state is [x; d], with d(k+1) = d(k) + w(k). The window weights a move of d by the inverse of the model's `walk`, and the arrival weight is the inverse of P∞ on [x; d]. With no limit active the estimate, d̂ included, is that filter's: an offset the plant's model does not explain goes to d̂ rather than to x̂. The readings must detect d, so ND ≤ NY, else it does not compile.

With `Ts`: The model is that of `design::kalman(plant, Ts, …)`. A `CustomDisturbance`'s B_d is continuous and discretized with the plant, and `walk` is the density of d's walk. The noise on [x; d] is one period of ẋ = Ax + B_d d + Gw, ḋ = w_d (Van Loan, cross terms included). A late reading holds d as it was when the reading was taken. With an `InputDelay`, an `InputDisturbance` adds d to u on its way through the delay, so the delay states hold u + d and are not known. The window estimates them after the plant's states (`MheShape::holds_input_delay()` is false). Their shift holds no noise of its own, so the window weights it by the inverse of its small δ (see Algorithm). The window factor's pivots fall to about √ε of the Hessian's diagonal, and such a design does not deploy in float: `.as<float>()` is `singular`. A load on the plant itself, `CustomDisturbance{.Bd = plant.B}` or a `PlantDisturbance`, leaves the delay states out of the QP.

- `design::mpc`

With a filter, which it needs, the law holds `y_ref` without offset. This is the disturbance model of Muske and Badgwell, and of Pannocchia and Rawlings. The filter estimates `[x; d]`, and `d̂` enters the QP through `B_d` and `C_d`, so the predictions and the output limits carry it. Each tick the target holds the outputs in the model's `.outputs` at `y_ref` under `d̂`, or every output when it lists none. `Qy` and an `OutputLimits` still cover every output: `CustomDisturbance{.Bd = …, .outputs = {0}}` on a plant with four outputs weights all four, holds the first at a scalar `y_ref`, and pulls the others to the target's values. More held outputs than inputs do not compile, and neither does an empty list on a plant with more outputs than inputs. With as many as inputs the target must be unique (`singular` otherwise). More disturbance states than outputs do not compile, and the readings must detect the augmented model (`not_detectable` otherwise, with a `KalmanNoise`). They do not detect an output disturbance on a plant with a pole at `z = 1`: use an `InputDisturbance` there, as MATLAB® does on integrating plants.

- `design::observer`

Without `Ts`: The filter estimates [x; d], with ND integrating disturbances after the plant's states. List the plant's poles, then those of d. ND ≤ NY, else it does not compile.

With `Ts`: The d of a disturbance model other than an `InputDisturbance` is a state of the plant held over the period.

- `design::state_feedback`

With a filter, which it needs, the law is an LQG whose filter estimates `[x; d]`. It holds `y_ref` at the target under `d̂`, `u = u_t − K·(x̂ − x_t)`, with the same gain (see Algorithm). More disturbance states than readings do not compile, and neither do more held outputs than inputs (a model that lists none, on a plant with more outputs than inputs). Beside a `TrackedOutputs`, `d̂` takes the offset off the outputs the model lists, or off every tracked one when it lists none. Beside an `IntegralAction`, each lists its own outputs, with none in both: the integrators take the offset off theirs, and `d̂` off its own. The target under `d̂` also holds the integrated outputs, so the two do not work against each other. Without a `TrackedOutputs` beside the two, every output is tracked, with `y_ref` in the order of `y`.

## References

- "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings, 2003), AIChE Journal 49(2)
- "Disturbance modeling for offset-free linear model predictive control" (Muske & Badgwell, 2002), Journal of Process Control 12(5)
