# OperatingPoint

Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about.

Header <damp/systems/operating_point.hpp>, Kind design::kind::OperatingPoint, Category Operating point and trim

## Description

```cpp
// pendulum: a PlantModel, x = [angle, rate], u = torque, y = angle; kTs: a relay test's period
const auto lin = design::linearize(pendulum, design::OperatingPoint{.x = {0.5, 0.0}, .u = -4.7});
const auto held = design::trim(pendulum, design::OperatingPoint{.x = {0.5, 0.0}}, design::FixedStates{0});
const auto test = design::relay_test({.amplitude = 1.0}, kTs, design::OperatingPoint{.x = {}, .u = 0.25, .y = 1.0});
const auto there = design::linearize(pendulum, design::OperatingPoint{.x = x0, .u = u0}); // ColVecs in hand
```

Each field is a flat brace list, a number for one entry, or a `ColVec`, and gives its size and the scalar type. A field left out has size 0. A design that needs it either fills it in (`design::linearize` takes 0) or says at compile time that it is missing.

Fields are matched by position, so leave out only the last ones: `{.x}` or `{.x, .u}`. Write `{}` for a field you skip before one you give, as in `OperatingPoint{.x = {}, .u = 0.25, .y = 1.0}` for a relay test, whose loop has no state. Without the `.x = {}`, `{.u = ..., .y = ...}` is read as x and u and does not compile. The scalar type is that of the first field given (`double` for integers), and the other fields are converted to it, but for a `ColVec` in another scalar, which does not compile.

On a design whose plant is a `StateSpace` (`state_feedback`, `mpc`, `kalman`, `observer`, `mhe`, and the model inverses), the option is the point that the model is about. There, `x` and `u` left out are 0, and `y` left out is the model's `C·x + D·u`. A linearization as the plant carries its own point, and the option beside one does not compile.

A law or a filter designed about a point takes and returns absolute values, and works in deviations from the point inside. Each tick subtracts the point from a reading once, keeps the state as a deviation, and adds the point back to the command and to an estimate it returns. So the point costs no precision beyond the reading's own: a `float` reading near `y_op` already carries half an ulp of `y_op`. A point that is large against the resolution the loop needs is a limit of the `float` reading, not of the law (see Known limitations: A large operating point in float, for the remedy).

```cpp
// A DC motor's speed held about 1000 rad/s, where 100 V holds it: the model is the deviation's
constexpr double kTs = 0.001; // [s]
constexpr StateSpace speed{.A = Matrix{{-20.0}}, .B = Matrix{{200.0}}, .C = Matrix{{1.0}}};
static constexpr auto kLqi = design::state_feedback(speed, kTs, design::LQRCost{.Q = 1.0, .R = 0.1},
                                                    design::IntegralAction{.Q = 100.0},
                                                    design::OperatingPoint{.x = 1000.0, .u = 100.0},
                                                    design::ActuatorLimits{.lower = 0.0, .upper = 120.0});
static constinit Law<kLqi, float>::Tunable law;
float speed_tick(float w_ref, float w) {
    return law.step(w_ref, ColVec{w}); // rad/s in, volts out, inside [0, 120] V
}
bool faster() { // at run time, the point a redesign moved to
    return law.set_operating_point(design::OperatingPoint{.x = 1500.0f, .u = 150.0f, .y = 1500.0f});
}
```

At run time, `set_operating_point(op)` moves a law or a filter to another point of the same plant, with `.x` and `.u` left out 0, and `.y` given where the runtime reads it (a filter's readings, `y_ref` in y's units, output limits). The estimate and the limits stay where they are, and a point with an entry that is not finite is refused (false, nothing changed).

The law holds the point as a rest point: at `x_op` it commands `u_op`, and its filter predicts no motion there. With a `StateSpace`, you state that the model is that of the deviations about this point. No design can check it, because there is no nonlinear model to ask. A linearization carries the model's ẋ at its point, and a design refuses one that is not at rest with `DesignStatus::not_at_rest`.

The results of `linearize`, `trim`, and `relay_test` hold their point in `operating_point`.

A sampled simulation (`sim::simulate_sampled` and its siblings) reads `.u` alone: the input the plant holds until the first command arrives, 0 when the option is left out. Pass the point the law's design took, and a SIL that starts there with an `InputDelay` starts at rest.

## Fields

```cpp
design::OperatingPoint{.x = …, .u = …, .y = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.x` | `ColVec<NX, T>` | State at the point, in x's units (left out: none given, which a design reads as 0). |
| `.u` | `ColVec<NU, T>` | Input at the point, in u's units (left out: none given, which a design reads as 0). |
| `.y` | `ColVec<NY, T>` | Output at the point, in y's units (left out: none given, which a design reads as C·x + D·u). |

## Designs

- `design::adrc`

`adrc<NX>(spec, Ts, opts...)`: The loop's input and output where it works, `{.x = {}, .u, .y}`. The chain is that of the deviations: its states at the point are `[y_op, 0, …, 0]`, and $\hat f$ is 0 where `u_op` holds `y_op`. Without one the observer finds `u_op` itself, as a load of `-u_op`.

`adrc(plant, Ts, spec, opts...)`: As without a plant, the point of the `StateSpace`; a linearization as the plant carries its own.

- `design::kalman`

The result carries the point as `operating_point`, on the filter's model before the disturbance: the plant's x, each input delay state at the point's u, and each late reading's at its y. The runtime forms u − `u_op` and y − `y_op` itself, and its estimate is absolute (`FixedGainObserver`, `KalmanFilter`).

- `design::lag`

The loop's input and output where it works. The output is `u_op` plus the sections' own, and the limits are absolute. A design from its spec or its gains, or on a `TransferFunction`, has no states, so it takes `{.x = {}, .u, .y}`; a `StateSpace` takes the plant's point, and a linearization as the plant carries its own.

- `design::lead`

The loop's input and output where it works. The output is `u_op` plus the sections' own, and the limits are absolute. A design from its spec or its gains, or on a `TransferFunction`, has no states, so it takes `{.x = {}, .u, .y}`; a `StateSpace` takes the plant's point, and a linearization as the plant carries its own.

- `design::lead_lag`

The loop's input and output where it works. The output is `u_op` plus the sections' own, and the limits are absolute. A design from its spec or its gains, or on a `TransferFunction`, has no states, so it takes `{.x = {}, .u, .y}`; a `StateSpace` takes the plant's point, and a linearization as the plant carries its own.

- `design::linearize`

Where the model is linearized, and the point a design on the result runs about. Left out, the model is linearized at the origin and the result is about no point.

- `design::mhe`

The window's rows are the `StateLimits` less `x_op`, and the estimator works in absolute units about the point, each input delay state at `u_op` and each late reading's at `y_op`.

- `design::mpc`

The QP's rows are the limits less the point, each input delay state is at `u_op`, and the filter and the target carry the point, so the law works in absolute units.

- `design::nmpc`

A point where the plant can rest, in `.x` and `.u`. The law's reference where a tick gives none, and where the cost of the plan's end is computed.

- `design::observer`

The result carries the point as `operating_point`, on the filter's model before the disturbance. The runtime forms u − `u_op` and y − `y_op` itself, and its estimate is absolute.

- `design::output_inverse`

`y*` is then in y's units, and `x*` and `u*` are absolute (`OutputInverseResult::operating_point`).

- `design::pid`

On a `StateSpace` plant, the point its deviation model is about; a linearization carries its own. The law reads the point's u and y, the loop's, and none of its x: `step(r, y)` takes r and y in y's units and returns u in u's, the command's limits are absolute, and the terms read `r − y_op` and `y − y_op`. At the point the command is `u_op`, so a P or a PD holds the plant there, and a PI or a PID starts from it with its integral at 0. Setpoint weights act on the deviation, `b·(r − y_op) − (y − y_op)`. An `FOPDT`, an `Ultimate`, or a `TransferFunction` from a step or relay test is a deviation model with no states: it takes the loop's point where the test ran, `OperatingPoint{.x = {}, .u = {u_op}, .y = {y_op}}`, `.u` 0 where left out, `.y` required, and an `.x` refused at compile time. Gains have no plant, and refuse a point at compile time.

- `design::pr`

The loop's input and output where it works, `{.x = {}, .u, .y}`. The resonators hold no constant, so `u_op` passes beside them, and the command's limits are absolute. The `IntegralLimits` bound the resonators' sum alone, without `u_op`.

- `design::relay_test`

The loop's point. Give the bias `u_bias` in `.u`, the setpoint `r` in `.y` (each 0 if left out), and no state, `.x = {}`. The relay switches to `u_bias + d⁺` when `y < r − ε` and to `u_bias − d⁻` when `y > r + ε`. A point with an `.x`, or with more than one entry in `.u` or `.y`, does not compile.

- `design::smc`

The loop's input and output where it works, `{.x = {}, .u, .y}`. The command is `u_op` plus the relay's share, and the limits are absolute.

- `design::smith_predictor`

The loop's point where the step test ran, `{.x = {}, .u = {u_op}, .y = {y_op}}`, which the `FOPDT` is a deviation model about: `.u` 0 where left out, `.y` required, and an `.x` refused at compile time. The primary PID is about it, as on `design::pid`, with gains you have too, and the models run on the command less `u_op`: `step(r, y)`, the limits, `model_output()`, and `operating_point()` are absolute, and at rest at the point the command is `u_op`.

- `design::state_feedback`

The law runs about the point in absolute units, as about a linearization's, and the result carries it (`StateFeedbackResult::operating_point`).

- `design::state_feedforward`

Its `y` is not read. `x*` and `u*` are then absolute (`StateFeedforwardResult::operating_point`).

- `design::stsmc`

The loop's input and output where it works, `{.x = {}, .u, .y}`. The command is `u_op` plus the super-twisting terms, and the limits are absolute.

- `design::trim`

The values of the fixed entries, the initial guess for the free ones, and in `.y` the output targets. With a `.y` every output is held at its target, or only those a `TrackedOutputs` lists. A field left out is 0, and without an `OperatingPoint` the guess is the origin.

## Simulations

`sim::simulate_sampled`, `sim::simulate_lti_siso`, `sim::simulate_multirate`, `sim::simulate_two_rate`, `sim::simulate_two_rate_lti`.
