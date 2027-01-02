# MeasuredDisturbance

Feeds forward an input you measure but don't command, such as a load torque, a feed rate, or the ambient temperature, read each tick.

Header <damp/design/disturbance.hpp>, Kind design::kind::MeasuredDisturbance, Category Disturbances

## Description

The law's target becomes the steady state under the measured disturbance `d` (`res.target`, whose `target_d` maps `[d̂; d]`). An LQ law computes $u = u_t(y_{\text{ref}}, d) - K(x - x_t(y_{\text{ref}}, d))$. An MPC poses its QP about that target and holds `d` constant over the horizon. Where you know `d` ahead, a `DisturbancePreview` beside this option lets each tick give its value at every period of the horizon.

The runtime takes `d` each tick, after the reference and its feedforward: `control(y_ref, d)`, `control(y_ref, x_ref, u_ref, d)`, `step(y_ref, d, m)`, or `step(y_ref, x_ref, u_ref, d, m)`. A regulator takes no `y_ref`: `control(d)`, `step(d, m)`.

A filter (`KalmanNoise`, `ObserverPoles`, `ObserverGain`, or the window of an MHE) takes `d` as a known input after `u`, with input matrix `[B, B_d]` and its noise unchanged. Beside a disturbance model, its `d̂` then estimates only the part of the load that is not measured.

A regulator (no `TrackedOutputs`, `IntegralAction`, or disturbance model) holds every output at 0 under `d`. With as many outputs as inputs and no unique steady state, it is refused with `DesignStatus::singular`. With more outputs than inputs, no steady state holds them all (a motor law that reads both speed and current under a load torque), and the design does not compile. List the outputs to hold, at most one per input, with `TrackedOutputs{{i, ...}}`, and pass `y_ref = 0`.

`Bd` is in the plant's time domain: continuous on a continuous plant, where it is discretized with the plant by ZOH (`d` held over the period), and per step on a discrete one. With an `InputDelay`, `d` enters the plant directly and not the delay states, because it is not a command. With an `OutputDelay`, a late reading holds the plant's motion under `d` up to when it was taken. Unlike a disturbance model, `d` is read and not estimated, and it does not reach the readings directly.

```cpp
// A DC motor: x = [angle, speed], u = voltage, under a load torque a sensor reads, in volts
constexpr double kTs = 0.001; // [s]
constexpr StateSpace motor{
    .A = Matrix{{0.0, 1.0}, {0.0, -20.0}},
    .B = Matrix{{0.0}, {200.0}},
    .C = Matrix{{1.0, 0.0}},
};
// The load enters as the voltage does, against it
static constexpr auto kLqr = design::state_feedback(motor, kTs, design::LQRCost{.Q = diag(100.0, 0.01), .R = 0.1},
                                                    design::TrackedOutputs{0},
                                                    design::MeasuredDisturbance{.Bd = Matrix{{0.0}, {-200.0}}});
static constinit Law<kLqr, float> law;
float motor_tick(float angle_ref, float load, const ColVec<2, float>& x) {
    return law.step(angle_ref, ColVec{load}, x); // the load read now, then the measured state
}
```

`MeasuredDisturbance{Bd}` and `MeasuredDisturbance{.Bd = Bd}` take `NX`, `NM`, and the scalar type from the matrix. A scalar is one state's and one input's: `MeasuredDisturbance{.Bd = 0.5}`. `Bd` has one row per plant state, in the plant's scalar type; another size or type does not compile. An entry that is not finite is refused with `DesignStatus::non_finite_model`.

Note

Compare with MATLAB®'s measured-disturbance channels (`setmpcsignals`, `'MD'`).

## Fields

```cpp
design::MeasuredDisturbance{.Bd = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.Bd` | `Matrix<NX, NM, T>` | B_d (NX × NM): how d enters the plant's state update, in the plant's time domain. |

## Designs

- `design::adrc`

Feeds a measured load forward. Its `B_d` is on the chain's states, the output and its derivatives, so a load $b_d d$ on $y^{(n)}$ is a `B_d` whose last entry is $b_d$; the law takes d before the reading, `step(r, d, y)`.

- `design::kalman`

The known d is an input after u, and the model's D is [D, 0]. M, L, and P are those of the design without it, as d is not noise. Predict with [u; d].

- `design::mhe`

The runtime takes the known d after u, `step(y, [u; d])`.

- `design::mpc`

A regulator ticks `control(d)` and `step(d, m)`. Beside a disturbance model, the channels of `d` follow the estimated ones in the QP and the target, `[d̂; d]`.

- `design::observer`

The known d is an input after u, and the model's D is [D, 0]. The gain is the same without it. Predict with [u; d].

- `design::state_feedback`

Moves the steady-state target with the `d` read each tick, and leaves the gain as it is. For a constant `d`, this is the LQ-optimal law in the deviation from the steady state under `d`. An LQI or LQGI takes the steady state under `d` that holds its integrated outputs, so `d` is fed forward and the integrators take up what the model leaves.
