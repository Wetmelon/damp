# OutputDisturbance

Models an unmeasured offset on each reading as a random walk added to y, for offset-free tracking of the readings.

Header <damp/design/disturbance.hpp>, Kind design::kind::Disturbance, Category Disturbances

## Description

Adds one disturbance state per measured output: `B_d = 0` and `C_d = I`. The law then holds each reading itself at `y_ref`, whatever constant offset the model misses. An offset of the sensor's own is not told from the plant's, so it moves the plant: use it where the reading is what must be held. On a plant that integrates (a position from a speed), an offset on that reading is not told from the state, and the design is refused with `DesignStatus::not_detectable`: model the load as an `InputDisturbance` there.

```cpp
// A tank's temperature, under a heat loss that the model leaves out
constexpr double kTs = 0.1; // [s]
constexpr StateSpace tank{.A = Matrix{{-0.01}}, .B = Matrix{{0.05}}, .C = Matrix{{1.0}}};
static constexpr auto kLqg = design::state_feedback(tank, kTs, design::LQRCost{.Q = 1.0, .R = 0.1},
                                                    design::KalmanNoise{.Q = 0.01, .R = 0.04},
                                                    design::OutputDisturbance{.walk = 1e-4});
static constinit Law<kLqg, float> law;
float tank_tick(float temp_ref, float reading) {
    return law.step(temp_ref, reading); // the reading held at temp_ref with no offset
}
```

`design::state_feedback` and `design::mpc` take this option beside a filter (`KalmanNoise`, `ObserverPoles`, or `ObserverGain`), which is what estimates `d`. Without one it does not compile. It is one of the four models of an unmeasured disturbance, of which a design takes at most one: `InputDisturbance` (a load on each input), `OutputDisturbance` (an offset on each reading), `PlantDisturbance` (the plant's own `G` and `H`), and `CustomDisturbance` (a `B_d` and a `C_d` of your own). `design::kalman`, `design::observer`, and `design::mhe` take it alone, to estimate `d`, and `design::parameter_estimator` beside its parameters.

`outputs` works as in `InputDisturbance`, alone and beside a `TrackedOutputs` or an `IntegralAction`: list the outputs as `OutputDisturbance{0, 2}` (or `OutputDisturbance{{0, 2}}`), or write `OutputDisturbance{}` to correct every tracked output, which is every measured output without a `TrackedOutputs`. `walk` is the random walk of `d`, in `(units of y)²/s` on a continuous plant and per step on a discrete one, with the rules of `InputDisturbance::walk`.

Note

Compare with MATLAB®'s default MPC estimator, which uses this model: a step disturbance on each measured output.

## Fields

```cpp
design::OutputDisturbance{.outputs = {…}, .walk = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.outputs` | `size_t[NZ]` | Indices of the measured outputs held offset-free, each once (left out: every tracked output). |
| `.walk` | `Matrix<NDW, NDW, T>` | Sets the random walk q of d (ND × ND, positive definite): (units of y)²/s on a continuous plant, per step on a discrete one. A Kalman filter's design does not compile without it. |

## Designs

- `design::kalman`

Without `Ts`: The filter estimates [x; d], with ND integrating disturbances after the plant's state. The plant's process noise enters through G as without one, and the model's `walk` is the covariance of d's random walk per step, so G is blkdiag(G, I) on [x; d]. The readings must detect d, so ND ≤ NY, else it does not compile.

With `Ts`: The process noise is one period of ẋ = Ax + Bu + B_d d + Gw, ḋ = w_d, with the density `noise.Q` on w and the model's `walk`, a density too, on w_d. The discretization (Van Loan) includes the cross terms, as the walk of d moves x within the period. G is then I on [x; d].

- `design::mhe`

Without `Ts`: Makes the estimate offset-free. The model is that of `design::kalman`, with the same checks and messages: each window state is [x; d], with d(k+1) = d(k) + w(k). The window weights a move of d by the inverse of the model's `walk`, and the arrival weight is the inverse of P∞ on [x; d]. With no limit active the estimate, d̂ included, is that filter's: an offset the plant's model does not explain goes to d̂ rather than to x̂. The readings must detect d, so ND ≤ NY, else it does not compile.

With `Ts`: The model is that of `design::kalman(plant, Ts, …)`, and `walk` is the density of d's walk. The noise on [x; d] is one period of ẋ = Ax + B_d d + Gw, ḋ = w_d (Van Loan, cross terms included). A late reading holds d as it was when the reading was taken.

- `design::mpc`

`InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, and `CustomDisturbance`: With a filter, which it needs, the law holds `y_ref` without offset. This is the disturbance model of Muske and Badgwell, and of Pannocchia and Rawlings. The filter estimates `[x; d]`, and `d̂` enters the QP through `B_d` and `C_d`, so the predictions and the output limits carry it. Each tick the target holds the outputs in the model's `.outputs` at `y_ref` under `d̂`, or every output when it lists none. `Qy` and an `OutputLimits` still cover every output: `CustomDisturbance{.Bd = …, .outputs = {0}}` on a plant with four outputs weights all four, holds the first at a scalar `y_ref`, and pulls the others to the target's values. More held outputs than inputs do not compile, and neither does an empty list on a plant with more outputs than inputs. With as many as inputs the target must be unique (`singular` otherwise). More disturbance states than outputs do not compile, and the readings must detect the augmented model (`not_detectable` otherwise, with a `KalmanNoise`). They do not detect an output disturbance on a plant with a pole at `z = 1`: use an `InputDisturbance` there, as MATLAB® does on integrating plants.

- `design::observer`

Without `Ts`: The filter estimates [x; d], with ND integrating disturbances after the plant's states. List the plant's poles, then those of d. ND ≤ NY, else it does not compile.

With `Ts`: d is a state of the plant held over the period.

- `design::parameter_estimator`

`InputDisturbance`, `OutputDisturbance`, and `PlantDisturbance`: The filter estimates [x; d; θ], with the disturbances d between the plant's state and the parameters. Where d enters comes from your function at each θ, so an `InputDisturbance` is a force on whatever mass the estimate has. The `walk`, a density in (units of d)²/s, says how fast d may move. Keep it as small as the load allows: at a steady speed a load and a viscous friction look alike, and a d that may move fast takes the friction's share. The readings must detect d, so ND ≤ NY, else it does not compile.

- `design::state_feedback`

With a filter, which it needs, the law is an LQG whose filter estimates `[x; d]`. It holds `y_ref` at the target under `d̂`, `u = u_t − K·(x̂ − x_t)`, with the same gain (see Algorithm). More disturbance states than readings do not compile, and neither do more held outputs than inputs (a model that lists none, on a plant with more outputs than inputs). Beside a `TrackedOutputs`, `d̂` takes the offset off the outputs the model lists, or off every tracked one when it lists none. Beside an `IntegralAction`, each lists its own outputs, with none in both: the integrators take the offset off theirs, and `d̂` off its own. The target under `d̂` also holds the integrated outputs, so the two do not work against each other. Without a `TrackedOutputs` beside the two, every output is tracked, with `y_ref` in the order of `y`.

## References

- "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings, 2003), AIChE Journal 49(2)
- "Disturbance modeling for offset-free linear model predictive control" (Muske & Badgwell, 2002), Journal of Process Control 12(5)
