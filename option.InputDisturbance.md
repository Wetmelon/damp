# InputDisturbance

Models an unmeasured load or actuator bias on each input as a random walk added to u, for offset-free tracking.

Header <damp/design/disturbance.hpp>, Kind design::kind::Disturbance, Category Disturbances

## Description

The standard offset-free model for a load or an actuator bias, with one disturbance state per plant input: `B_d = B` and `C_d = D`. A filter estimates `d` on `[x; d]`, and the law's target is the steady state under `d̂`, so a constant load leaves no steady-state offset at the held outputs.

```cpp
// A DC motor: x = [angle, speed], u = voltage, y = angle, under a load it does not measure
constexpr double kTs = 0.001; // [s]
constexpr StateSpace motor{
    .A = Matrix{{0.0, 1.0}, {0.0, -20.0}},
    .B = Matrix{{0.0}, {200.0}},
    .C = Matrix{{1.0, 0.0}},
};
// The load, in volts, may drift about 1 V in 0.1 s: q = 1² / 0.1
static constexpr auto kLqg = design::state_feedback(motor, kTs, design::LQRCost{.Q = diag(100.0, 0.01), .R = 0.1},
                                                    design::KalmanNoise{.Q = diag(0.0, 10.0), .R = 1e-6},
                                                    design::InputDisturbance{.walk = 10.0});
static constinit Law<kLqg, float> law;
float motor_tick(float angle_ref, float angle) {
    return law.step(angle_ref, angle); // the angle held at angle_ref with no offset, the load learned in d̂
}
```

`design::state_feedback` and `design::mpc` take this option beside a filter (`KalmanNoise`, `ObserverPoles`, or `ObserverGain`), which is what estimates `d`. Without one it does not compile. It is one of the four models of an unmeasured disturbance, of which a design takes at most one: `InputDisturbance` (a load on each input), `OutputDisturbance` (an offset on each reading), `PlantDisturbance` (the plant's own `G` and `H`), and `CustomDisturbance` (a `B_d` and a `C_d` of your own). `design::kalman`, `design::observer`, and `design::mhe` take it alone, to estimate `d`, and `design::parameter_estimator` beside its parameters.

Beside a `TrackedOutputs`, `outputs` lists which of its outputs `d̂` corrects: every one when it is left out. Beside an `IntegralAction`, each option must list its own outputs, or the call does not compile. An output that both list, or one that is not tracked, is refused with `DesignStatus::bad_index_lists`. A tracked output that neither lists is held by feedforward alone, where a load leaves an offset.

List the outputs as `InputDisturbance{0, 2}` (or `InputDisturbance{{0, 2}}`). `InputDisturbance{}` corrects every tracked output, which is every measured output without a `TrackedOutputs`. Give the random walk in `walk`: `InputDisturbance{.walk = 10.0}`, or `InputDisturbance{.outputs = {0}, .walk = diag(1.0, 4.0)}`. A scalar is the walk of a single disturbance, and a matrix gives its size.

The walk `q` is `ND × ND` and positive definite. On a continuous plant it is a density in `(units of d)²/s`, and on a discrete plant it is a covariance per step. Here `d` is in the units of `u`. The disturbance drifts by $\sigma = \sqrt{q \tau}$ in $\tau$ seconds ($\sqrt{q k}$ in $k$ steps on a discrete plant). Choose $q = \sigma^2 / \tau$ from how far the disturbance may move in a given time: a larger `q` lets `d̂` follow it faster.

A Kalman filter's design reads the walk (a `KalmanNoise` option, `design::kalman`, or `design::mhe`). There, a model without a walk does not compile, and a walk that is not positive definite (a `d` that never moves, which no filter learns) is refused with `DesignStatus::bad_weights`. A filter with placed poles or a given gain (`ObserverPoles`, `ObserverGain`) does not read the walk and only checks its size.

## Fields

```cpp
design::InputDisturbance{.outputs = {…}, .walk = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.outputs` | `size_t[NZ]` | Indices of the measured outputs held offset-free, each once (left out: every tracked output). |
| `.walk` | `Matrix<NDW, NDW, T>` | Sets the random walk q of d (ND × ND, positive definite): (units of u)²/s on a continuous plant, per step on a discrete one. A Kalman filter's design does not compile without it. |

## Designs

- `design::kalman`

Without `Ts`: The filter estimates [x; d], with ND integrating disturbances after the plant's state. The plant's process noise enters through G as without one, and the model's `walk` is the covariance of d's random walk per step, so G is blkdiag(G, I) on [x; d]. The readings must detect d, so ND ≤ NY, else it does not compile.

With `Ts`: The process noise is one period of ẋ = Ax + Bu + B_d d + Gw, ḋ = w_d, with the density `noise.Q` on w and the model's `walk`, a density too, on w_d. The discretization (Van Loan) includes the cross terms, as the walk of d moves x within the period. G is then I on [x; d].

- `design::mhe`

Without `Ts`: Makes the estimate offset-free. The model is that of `design::kalman`, with the same checks and messages: each window state is [x; d], with d(k+1) = d(k) + w(k). The window weights a move of d by the inverse of the model's `walk`, and the arrival weight is the inverse of P∞ on [x; d]. With no limit active the estimate, d̂ included, is that filter's: an offset the plant's model does not explain goes to d̂ rather than to x̂. The readings must detect d, so ND ≤ NY, else it does not compile.

With `Ts`: The model is that of `design::kalman(plant, Ts, …)`, and `walk` is the density of d's walk. The noise on [x; d] is one period of ẋ = Ax + B_d d + Gw, ḋ = w_d (Van Loan, cross terms included). A late reading holds d as it was when the reading was taken.

With `Ts`: With an `InputDelay` it adds d to u on its way through the delay, so the delay states hold u + d and are not known. The window estimates them after the plant's states (`MHEShape::holds_input_delay()` is false), which makes the QP larger. A load on the plant itself, `CustomDisturbance{.Bd = plant.B}` or a `PlantDisturbance`, leaves the delay states out of it.

- `design::mpc`

`InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, and `CustomDisturbance`: With a filter, which it needs, the law holds `y_ref` without offset. This is the disturbance model of Muske and Badgwell, and of Pannocchia and Rawlings. The filter estimates `[x; d]`, and `d̂` enters the QP through `B_d` and `C_d`, so the predictions and the output limits carry it. Each tick the target holds the outputs in the model's `.outputs` at `y_ref` under `d̂`, or every output when it lists none. `Qy` and an `OutputLimits` still cover every output: `CustomDisturbance{.Bd = …, .outputs = {0}}` on a plant with four outputs weights all four, holds the first at a scalar `y_ref`, and pulls the others to the target's values. More held outputs than inputs do not compile, and neither does an empty list on a plant with more outputs than inputs. With as many as inputs the target must be unique (`singular` otherwise). More disturbance states than outputs do not compile, and the readings must detect the augmented model (`not_detectable` otherwise, with a `KalmanNoise`). They do not detect an output disturbance on a plant with a pole at `z = 1`: use an `InputDisturbance` there, as MATLAB® does on integrating plants.

- `design::observer`

The filter estimates [x; d], with ND integrating disturbances after the plant's states. List the plant's poles, then those of d. ND ≤ NY, else it does not compile.

- `design::parameter_estimator`

`InputDisturbance`, `OutputDisturbance`, and `PlantDisturbance`: The filter estimates [x; d; θ], with the disturbances d between the plant's state and the parameters. Where d enters comes from your function at each θ, so an `InputDisturbance` is a force on whatever mass the estimate has. The `walk`, a density in (units of d)²/s, says how fast d may move. Keep it as small as the load allows: at a steady speed a load and a viscous friction look alike, and a d that may move fast takes the friction's share. The readings must detect d, so ND ≤ NY, else it does not compile.

- `design::state_feedback`

With a filter, which it needs, the law is an LQG whose filter estimates `[x; d]`. It holds `y_ref` at the target under `d̂`, `u = u_t − K·(x̂ − x_t)`, with the same gain (see Algorithm). More disturbance states than readings do not compile, and neither do more held outputs than inputs (a model that lists none, on a plant with more outputs than inputs). Beside a `TrackedOutputs`, `d̂` takes the offset off the outputs the model lists, or off every tracked one when it lists none. Beside an `IntegralAction`, each lists its own outputs, with none in both: the integrators take the offset off theirs, and `d̂` off its own. The target under `d̂` also holds the integrated outputs, so the two do not work against each other. Without a `TrackedOutputs` beside the two, every output is tracked, with `y_ref` in the order of `y`.

## References

- "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings, 2003), AIChE Journal 49(2)
- "Disturbance modeling for offset-free linear model predictive control" (Muske & Badgwell, 2002), Journal of Process Control 12(5)
