# Model checks and reduction

Stability, controllability, and observability tests, Gramians, minimal realizations, balanced reduction, and the elimination of chosen states.

Before you design, check the model. The stability tests (`stability::is_stable`, `is_controllable`, `is_observable`, and the Gramians) take a `StateSpace`, and those that depend on the time domain read it from `.Ts`. A design refuses a plant it cannot stabilize, and the tests tell you why before you get there: an unstable mode the input does not reach, or a state the readings do not show.

Then cut what the model does not need. `design::minreal` removes the modes the input cannot move or the output does not show, such as those a chain of connections leaves behind, and cancels a `ZPK`'s matching poles and zeros. `design::balanced_reduction` keeps the states that carry the most from input to output, ranked by their Hankel singular values (`design::hankel_singular_values`, under More functions, gives them, to pick the order from); its states mix the model's own. `design::eliminate_states` drops states you pick, such as a fast electrical pole, and keeps the others in their own units, so the weights, sensors, and observers written for them still fit. Both reductions can keep the DC gain exact (`ModelReductionMethod::MatchDC`).

## Example

```cpp
// A two-mass drive: a motor turns a load through a flexible shaft. x = [current [A], motor speed
// [rad/s], shaft twist [rad], load speed [rad/s]], u = voltage [V], y = load speed.
constexpr double kTs = 1e-3;    // [s]
constexpr double kR = 1.0;      // [Ω] winding resistance
constexpr double kL = 0.2e-3;   // [H] winding inductance: the current's pole is at −R/L = −5000 rad/s
constexpr double kKt = 0.1;     // [N·m/A] torque constant, equal to the back-EMF constant [V·s/rad]
constexpr double kJm = 1e-3;    // [kg·m²] motor inertia
constexpr double kJl = 4e-3;    // [kg·m²] load inertia
constexpr double kShaft = 50.0; // [N·m/rad] shaft stiffness
constexpr double kC = 0.02;     // [N·m·s/rad] shaft damping
constexpr double kB = 1e-3;     // [N·m·s/rad] load friction

constexpr StateSpace drive{
    .A = {{-kR / kL, -kKt / kL, 0.0, 0.0}, {kKt / kJm, -kC / kJm, -kShaft / kJm, kC / kJm}, {0.0, 1.0, 0.0, -1.0}, {0.0, kC / kJl, kShaft / kJl, -(kC + kB) / kJl}},
    .B = {{1.0 / kL}, {0.0}, {0.0}, {0.0}},
    .C = {{0.0, 0.0, 0.0, 1.0}},
};

// Check: stable, the voltage reaches every state, and the load speed shows every state
static_assert(stability::is_stable(drive));
static_assert(stability::is_controllable(drive) && stability::is_observable(drive));

// How much each balanced state carries from the voltage to the load speed: about 4.5, 0.30, 0.30,
// and 5e-6. The last is a millionth of the first, so three states are enough.
constexpr auto sigma = design::hankel_singular_values(drive);

// Three balanced states, the weakest dropped, with an error bound of 2·σ₄. MatchDC keeps the DC
// gain exact; the states are mixtures of the drive's own.
constexpr auto balanced = design::balanced_reduction<3>(drive, design::ModelReductionMethod::MatchDC);

// Or drop the current itself, state 0, held at its steady state: the other three stay the motor
// speed, the twist, and the load speed, in their own units, with the DC gain exact
constexpr auto no_current = design::eliminate_states<0>(drive);

// A law on those three states, which a motor encoder and a load encoder give, designed without the
// current's pole
static constexpr auto             kRes = design::state_feedback(*no_current, kTs, design::BrysonWeights{.x_max = {50.0, 0.01, 50.0}, .u_max = {24.0}});
static constinit Law<kRes, float> law;

// Each 1 ms: the speeds and the twist in, the voltage out
float drive_tick(const ColVec<3, float>& x) {
    return law.step(x);
}
```

## Designs

| Design | What it does |
| --- | --- |
| `minreal` | Reduces a model to a minimal realization, without the modes that its inputs cannot move or its outputs do not show. |
| `balanced_reduction` | Reduces a stable model to `NR` states, the ones that carry the most from input to output. |
| `eliminate_states` | Eliminates chosen states of a model, such as a motor's fast electrical pole, and keeps the others physical. |

## Blocks

| Block | What it does |
| --- | --- |
| Stability tests | Tests a linear model's stability, controllability, and observability, and computes its Gramians. |

## More functions

| Function | What it does |
| --- | --- |
| `balanced_realization` | Transforms a stable model to balanced coordinates, where each state is as controllable as it is observable. |
| `hankel_singular_values` | Computes the Hankel singular values of a stable model, which measure how much each balanced state carries from input to output. |
