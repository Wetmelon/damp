# OperatingPoint

Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about.

Header <damp/systems/operating_point.hpp>, Kind design::kind::OperatingPoint, Category Operating point and trim

## Description

```cpp
const auto lin = design::linearize(pendulum, design::OperatingPoint{.x = {0.5, 0.0}, .u = {-4.7}});
const auto held = design::trim(pendulum, design::OperatingPoint{.x = {0.5, 0.0}}, design::FixedStates{0});
const auto test = design::relay_test({.amplitude = 1.0}, kTs, design::OperatingPoint{.x = {}, .u = {0.25}, .y = {1.0}});
const auto there = design::linearize(pendulum, design::OperatingPoint{.x = x0, .u = u0}); // ColVecs in hand
```

The sizes and the scalar type come from the brace lists or `ColVec`s you give, as a `StateSpace`'s do. A field left out has size 0. A design that needs it either fills it in (`design::linearize` takes 0) or says at compile time that it is missing.

Fields are matched by position, so leave out only the last ones: `{.x}` or `{.x, .u}`. Write `{}` for a field you skip before one you give, as in `OperatingPoint{.x = {}, .u = {0.25}, .y = {1.0}}` for a relay test, whose loop has no state. Without the `.x = {}`, `{.u = ..., .y = ...}` is read as x and u and does not compile. The scalar type is that of the first field given (`double` for integers), and the other fields are converted to it. The fields are either all brace lists or all `ColVec`s.

On a design whose plant is a `StateSpace` (`state_feedback`, `mpc`, `kalman`, `observer`, `mhe`, and the model inverses), the option is the point that the model is about. There, `x` and `u` left out are 0, and `y` left out is the model's `C·x + D·u`. A linearization as the plant carries its own point, and the option beside one does not compile.

A law or a filter designed about a point takes and returns absolute values, and works in deviations from the point inside. Each tick subtracts the point from a reading once, keeps the state as a deviation, and adds the point back to the command and to an estimate it returns. So the point costs no precision beyond the reading's own: a `float` reading near `y_op` already carries half an ulp of `y_op`. A point that is large against the resolution the loop needs is a limit of the `float` reading, not of the law (see `Known limitations`, "A large operating point in float", for the remedy).

The law holds the point as a rest point: at `x_op` it commands `u_op`, and its filter predicts no motion there. With a `StateSpace`, you state that the model is that of the deviations about this point. No design can check it, because there is no nonlinear model to ask. A linearization carries the model's ẋ at its point, and a design refuses one that is not at rest with `DesignStatus::not_at_rest`.

The results of `linearize`, `trim`, and `relay_test` hold their point in `operating_point`.

## Fields

```cpp
design::OperatingPoint{.x = …, .u = …, .y = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.x` | `ColVec<NX, T>` | State at the point. |
| `.u` | `ColVec<NU, T>` | Input at the point. |
| `.y` | `ColVec<NY, T>` | Output at the point. |

## Designs

- `design::kalman`

The result carries the point as `operating_point`, on the filter's model before the disturbance: the plant's x, each input delay state at the point's u, and each late reading's at its y. The runtime forms u − `u_op` and y − `y_op` itself, and its estimate is absolute (`FixedGainObserver`, `KalmanFilter`).

- `design::linearize`

Where the model is linearized, and the point a design on the result runs about. Left out, the model is linearized at the origin and the result is about no point.

- `design::mhe`

The window's rows are the `StateLimits` less `x_op`, and the estimator works in absolute units about the point, each input delay state at `u_op` and each late reading's at `y_op`.

- `design::mpc`

The QP's rows are the limits less the point, each input delay state is at `u_op`, and the filter and the target carry the point, so the law works in absolute units.

- `design::observer`

The result carries the point as `operating_point`, on the filter's model before the disturbance. The runtime forms u − `u_op` and y − `y_op` itself, and its estimate is absolute.

- `design::output_inverse`

`y*` is then in y's units, and `x*` and `u*` are absolute (`OutputInverseResult::operating_point`).

- `design::relay_test`

The loop's point. Give the bias `u_bias` in `.u`, the setpoint `r` in `.y` (each 0 if left out), and no state, `.x = {}`. The relay switches to `u_bias + d⁺` when `y < r − ε` and to `u_bias − d⁻` when `y > r + ε`. A point with an `.x`, or with more than one entry in `.u` or `.y`, does not compile.

- `design::state_feedback`

The law runs about the point in absolute units, as about a linearization's, and the result carries it (`StateFeedbackResult::operating_point`).

- `design::state_feedforward`

Its `y` is not read. `x*` and `u*` are then absolute (`StateFeedforwardResult::operating_point`).

- `design::trim`

The values of the fixed entries, the initial guess for the free ones, and in `.y` the output targets. With a `.y` every output is held at its target, or only those a `TrackedOutputs` lists. A field left out is 0, and without an `OperatingPoint` the guess is the origin.
