# State feedback

LQR, LQI, LQG, and pole placement, for a plant with several states, inputs, or readings. Integral action, a Kalman filter, delays, and limits are options.

## Overview

State feedback is where to go when one PID per loop is not enough: a plant with several states to feed back, inputs that move the same outputs, or an unstable plant such as a pendulum or a balancer. One call designs the law, `design::state_feedback(plant, kTs, spec, options...)`, from a continuous `StateSpace` and a sample time. It deploys as `static constinit Law<kRes, float> law;` and ticks with `law.step(y_ref, m)` each period.

The spec sets the gain:

| What you have | Spec |
| --- | --- |
| Weights on the states and the inputs | `LQRCost{.Q, .R}` |
| The largest acceptable value of each state and input, in their units | `BrysonWeights{.x_max, .u_max}` |
| Closed-loop poles to place | `Poles` or `JordanPoles` |
| A gain you already have | `Gain{.K}` |

The options pick the kind of law:

| What you measure and want | Options | Law |
| --- | --- | --- |
| Every state, regulated to 0 | None | LQR |
| Every state, and outputs held at `y_ref` where the model is exact | `TrackedOutputs` | LQR |
| Every state, and outputs held at `y_ref` under a constant load or model error | `IntegralAction` | LQI |
| Some outputs only | A `KalmanNoise`, `ObserverPoles`, or an `ObserverGain`: a filter estimates the state | LQG |
| Some outputs only, held at `y_ref` under a constant load | A filter, with an `IntegralAction` | LQGI |
| The same, without integrators | A filter, with a disturbance model such as `InputDisturbance`: the law cancels the load it estimates | LQG with a disturbance model |

`StateFeedback` is the one runtime of every kind, and `LQR`, `LQI`, `LQG`, and `LQGI` are its names for each. The Guide compares the three ways to hold `y_ref`, and its table of state-space laws lists what each kind reads and limits. The filter's noise and poles are those of Kalman filters and observers.

Every kind takes the same limits and delays as options: `ActuatorLimits`, `ActuatorRateLimits`, and a `StateLimits` on the reference of one state, which the gain's outer terms ask for, and `InputDelay` or `OutputDelay` for a plant whose command or reading arrives late. The law clamps into its limits and its integrators hold against the clamp (Limits and anti-windup).

The rest of the topic feeds a law:

| What you want | What to use |
| --- | --- |
| The input that moves the model along a state trajectory, for a law's `x_ref` and `u_ref` | `design::state_feedforward`, in the trajectory feedforward example |
| The state and the input that make the outputs follow a previewed reference | `design::output_inverse`, in the same example |

An outer law around an inner one is under Cascade control. The servo cascade example runs a position LQGI around a motor's current loop.

## Example

```cpp
// Two heated zones of one block, coupled through the wall between them:
// x = y = [T1, T2], each zone's temperature above ambient [K], u = [P1, P2], each heater's power [W]
constexpr double     kTs = 0.1;    // [s]
constexpr double     kC = 50.0;    // [J/K] heat capacity of each zone
constexpr double     kOut = 0.005; // [1/s] loss to ambient, 1/(C·R) with R = 4 K/W
constexpr double     kWall = 0.02; // [1/s] flow through the wall, 1/(C·R12) with R12 = 1 K/W
constexpr StateSpace plant{
    .A = Matrix{{-kOut - kWall, kWall}, {kWall, -kOut - kWall}},
    .B = Matrix{{1.0 / kC, 0.0}, {0.0, 1.0 / kC}},
    .C = Matrix{{1.0, 0.0}, {0.0, 1.0}},
};

// The cost by tolerances (Bryson's rule): 0.5 K on each zone, a heater's full 40 W
constexpr auto cost = design::BrysonWeights{.x_max = {0.5, 0.5}, .u_max = {40.0, 40.0}};

// An LQI on both zones from the continuous plant, sampled at kTs. An integrator on each temperature
// takes out what the model misses (a draft, a heater weaker than rated). The heaters only heat, 0 to
// 40 W, and the integrators hold while a heater is at a limit.
static constexpr auto kRes = design::state_feedback(
    plant,
    kTs,
    cost,
    design::IntegralAction{.integral_max = ColVec{20.0, 20.0}},
    design::ActuatorLimits{.lower = {0.0, 0.0}, .upper = {40.0, 40.0}}
);

// The law in float, its gains and limits constants of the type. A failed design does not compile.
static constinit Law<kRes, float> law;

// Each 100 ms: both temperatures in, both powers out, each inside 0 to 40 W
ColVec<2, float> heater_tick(const ColVec<2, float>& y_ref, const ColVec<2, float>& temperatures) {
    return law.step(y_ref, temperatures);
}
```

## Designs

| Design | What it does |
| --- | --- |
| `state_feedback` | Designs an LQR, LQI, LQG, or LQGI, or a state-feedback law whose gain is placed or given, that regulates the plant to zero or holds its outputs at `y_ref`. |
| `state_feedforward` | Computes the feedforward input for a state reference by inverting the model. |
| `output_inverse` | Computes a stable inverse of a model, which gives the state and the input that make its outputs follow a reference. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `StateFeedback` | Runs a state-feedback law, `u = u* − K·(x̂ − x*)`, on the measured state or on an estimator's estimate of it. |
| `StateFeedforward` | Runs a plant-inversion feedforward: the input that moves the model from one state reference to the next. |
| `OutputInverse` | Runs a stable inverse of a model: the state and the input that make its outputs follow a reference over a preview. |

## C++ types

| Page | What it does |
| --- | --- |
| LQ shape | Gives the sizes of an LQ controller in its C++ type, for the rare place where you write the type out yourself: `LQR<LQShape{.nx = 2, .nu = 1}, float>`. |

## Options

| Option | What it does |
| --- | --- |
| `ActuatorRateLimits` | Bounds how fast the command moves, its slew rate, per input, in the input's units per second. |
| `IntegralLimits` | Bounds the integral's own share of the command, per input, in the command's units. |
| `IntegralAction` | Adds an integrator on each tracked output's error, with its own cost. |
| `SetpointWeights` | Weights the reference in the terms beside the integral: a PID's proportional and derivative terms, or an LQ law's feedforward. |
| `Handover` | Makes the return from `track()` bumpless: the command starts at the tracked input and fades to the law's own with time constant `fade_time`. |
| `Require` | Refuses a design whose loop misses the margins given, with `DesignStatus::margins_not_met`. |
| `AntiWindup` | Sets how fast a law's integral term unwinds after a clamp. |

## Specs

| Spec | What it does |
| --- | --- |
| `LQRCost` | Weights the states, the inputs, and their cross term in an LQ cost: ∫ (xᵀQx + uᵀRu + 2xᵀNu) dt, or its sum per step on a discrete plant. |
| `BrysonWeights` | Weights the cost of an LQ gain or an MPC by the largest acceptable value of each signal, by Bryson's rule. |
| `Poles` | Places the closed-loop poles, in place of an LQ cost or a PID tuning rule. |
| `JordanPoles` | Places the closed-loop poles in a Jordan structure you give, and optimizes the free eigenvectors of several inputs for a chosen objective. |
| `Gain` | Gives the state-feedback gain K directly, in place of an LQ cost or poles. |

Its designs take others too, which several topics share: they are under options and specs.
