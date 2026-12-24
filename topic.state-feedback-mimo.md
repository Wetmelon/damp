# State feedback (MIMO)

LQ controllers on every state, with tracking, integrators, filters, delays, and limits, model inverses for feedforward, and inner loops closed for a cascade.

State feedback is where to go when one PID per loop is not enough: a plant with several states to feed back, inputs that move the same outputs, or an unstable plant such as a pendulum or a balancer. One call designs the law, `design::state_feedback(plant, kTs, spec, options...)`, from a continuous `StateSpace` and a sample time. It deploys as `static constinit Law<kRes, float> law;` and ticks with `law.step(y_ref, m)` each period. The spec sets the gain: an `LQRCost` (weights `Q` and `R`), `BrysonWeights` (the largest acceptable value of each state and input, in their units), `Poles` or `JordanPoles` (closed-loop poles you place), or a `Gain` you already have.

The options pick the kind of law. With every state measured, the law is an LQR: a regulator to 0, or, with `TrackedOutputs`, a law that holds chosen outputs at `y_ref` through the model's steady state. That is exact only when the model is. An `IntegralAction` makes it an LQI, whose integrators take out a constant load or model error. With only some outputs measured, a `KalmanNoise` (or `ObserverPoles`, or an `ObserverGain`) adds a filter that estimates the state from the readings: an LQG, or an LQGI with an `IntegralAction`. An LQG with a disturbance model (`InputDisturbance`, for example) holds `y_ref` without offset and without integrators, through the load it estimates. The Guide compares the three ways to hold `y_ref`, and its table of state-space laws lists what each kind reads and limits. The filter's noise and poles are those of Kalman filters and observers.

Every kind takes the same limits and delays as options: `ActuatorLimits`, `ActuatorRateLimits`, and a `DemandLimit` on what the outer terms ask of one state, and `InputDelay` or `OutputDelay` for a plant whose command or reading arrives late. The law clamps into its limits and its integrators hold against the clamp (Limits and anti-windup). `StateFeedback` is the one runtime of every kind, and `LQR`, `LQI`, `LQG`, and `LQGI` are its names for each.

The rest of the topic feeds a law and builds on it. `state_feedforward` gives the input that moves the model along a state trajectory, and `output_inverse` the state and the input that make the outputs follow a previewed reference: both feed a law's `x_ref` and `u_ref`, as in the trajectory feedforward example. `close_loop` closes a designed inner law on its plant, so an outer law can be designed on the closed loop, as in a cascade: the servo cascade example designs a position LQGI on a motor's closed current loop. `Cascade` runs two SISO laws that way, both at one period. `discretize_lqr_cost` gives the weights per step of a continuous cost, the ones a design at `Ts` uses. `Law` is the deploy type of every design in the library, not of state feedback alone.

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
| `close_loop` | Closes a designed inner law on its plant, and gives the closed loop as the plant of an outer design. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `StateFeedback` | Runs a state-feedback law, `u = u* − K·(x̂ − x*)`, on the measured state or on an estimator's estimate of it. |
| `StateFeedforward` | Runs a plant-inversion feedforward: the input that moves the model from one state reference to the next. |
| `OutputInverse` | Runs a stable inverse of a model: the state and the input that make its outputs follow a reference over a preview. |

## Blocks

| Block | What it does |
| --- | --- |
| LQ shape | Names the sizes of an LQ law and the parts it holds, as one value: `LQR<LqShape{.nx = 2, .nu = 1}, float>`. |

## More functions

| Function | What it does |
| --- | --- |
| `discretize_lqr_cost` | Converts a continuous LQ cost to the weights per step that give the same cost when the input is held over each period. |

## Options

| Option | What it does |
| --- | --- |
| `ActuatorRateLimits` | Bounds how fast the command moves, its slew rate, per input, in the input's units per second. |
| `DemandLimit` | Caps what the outer terms of a state-feedback law may ask of one of its states, as an outer loop's limit does in a cascade. |
| `DemandLimits` | Nests several caps on what an LQ gain's terms ask of one state: each clamps the share of its own terms, and the clamped share feeds the cap around it. |
| `IntegralAction` | Adds an integrator on each tracked output's error, with its own cost, limits, and anti-windup. |
| `Handover` | Makes the return from `track()` bumpless: the command starts at the tracked input and fades to the law's own with time constant `fade_time`. |
| `DrivenReferences` | Selects the inner-loop references that the outer command drives, as in `DrivenReferences{0}`. |
| `InnerOutputs` | Selects the plant outputs that the inner law reads, as in `InnerOutputs{0}`. |
| `OuterOutputs` | Selects the plant outputs that the outer law reads, as in `OuterOutputs{1}`. |
| `InnerTicks` | Sets the number of inner-loop ticks per outer-loop tick, as in `InnerTicks{10}`. |

## Specs

| Spec | What it does |
| --- | --- |
| `LQRCost` | Weights the states, the inputs, and their cross term in an LQ cost: ∫ (xᵀQx + uᵀRu + 2xᵀNu) dt, or its sum per step on a discrete plant. |
| `BrysonWeights` | Weights an LQ cost by the largest acceptable value of each state or output and of each input, by Bryson's rule. |
| `Poles` | Places the closed-loop poles, in place of an LQ cost or a PID tuning rule. |
| `JordanPoles` | Places the closed-loop poles in a Jordan structure you give, and optimizes the free eigenvectors of several inputs for a chosen objective. |
| `Gain` | Gives the state-feedback gain K directly, in place of an LQ cost or poles. |

These are the ones only designs of Control take. The rest are under options and specs.
