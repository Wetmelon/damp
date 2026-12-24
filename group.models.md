# Models

Models of the plant every design starts from: linear models and their conversions, nonlinear models with their rest points and linearizations, and the checks and reductions to run before a design.

One model of the plant is what a design takes, what a simulation runs a law on, and what a filter predicts with. Write it the way physics gives it to you, in continuous time: a design takes the continuous plant with the sample time, `design::state_feedback(plant, kTs, …)`, and samples it itself, exactly for a command held over each period. A plant that is already discrete, such as an identified model, goes in without the sample time. A first law walks through one.

Which topic to read: LTI models for a linear plant, whether you have it as matrices (`StateSpace`), as a datasheet's transfer function (`TransferFunction`), or as poles and zeros (`ZPK`), and to convert, connect, and sample those models. Nonlinear models for a plant you have as its equations, ẋ = f(x, u): it finds where the plant rests (`design::trim`) and linearizes it there (`design::linearize`), which gives a linear design its plant, and it models friction. Model checks and reduction for what to do with a linear model before a design: test that it is stable, controllable, and observable, and cut the states that carry little. The example below goes through all three on two tanks: it trims and linearizes them, checks the linear model, and designs a law on it.

- LTI models: State-space, transfer-function, and zero-pole-gain models, the conversions between them, connections in series, in parallel, and in feedback, discretization, realizations and zeros, and Padé delays. (3 types, 2 functions, 3 pages of blocks)

- Nonlinear models: Plants written as their equations, in a lambda or a struct, with their Jacobians or without, friction, equilibrium (trim) finding, and linearization at an operating point. (2 functions, 1 runtime, 1 page of blocks)

- Model checks and reduction: Stability, controllability, and observability tests, Gramians, minimal realizations, balanced reduction, and the elimination of chosen states. (5 functions, 1 page of blocks)

## Example

```cpp
// Two tanks in a cascade: a pump fills the upper one, which drains through an orifice into the lower
// one, which drains in turn. x = [h1, h2], the levels [cm], u = the pump's flow [cm³/s], y = h2.
// An outflow grows as √h (Torricelli), so the model is nonlinear.
constexpr double kTs = 0.1;       // [s]
constexpr double kArea = 100.0;   // [cm²] each tank's cross-section
constexpr double kOrifice1 = 0.5; // [cm²] the upper tank's outlet
constexpr double kOrifice2 = 0.4; // [cm²] the lower tank's outlet
constexpr double kG = 981.0;      // [cm/s²]

constexpr auto tanks = [](const ColVec<2>& x, const ColVec<1>& u) {
    const double q1 = kOrifice1 * damp::sqrt(2.0 * kG * damp::max(x[0], 0.0)); // upper to lower [cm³/s]
    const double q2 = kOrifice2 * damp::sqrt(2.0 * kG * damp::max(x[1], 0.0)); // lower to the drain
    return ColVec{(u[0] - q1) / kArea, (q1 - q2) / kArea};
};
constexpr auto lower_level = [](const ColVec<2>& x, const ColVec<1>&) { return ColVec{x[1]}; };

// Trim: the flow and the upper level that hold the lower tank at 30 cm, from a rough guess
constexpr auto held = design::trim(tanks, lower_level, design::OperatingPoint{.x = {20.0, 20.0}, .u = {100.0}, .y = {30.0}});
static_assert(held.success); // certified: ẋ = 0 and h2 = 30 cm, to rounding

// Linearize there: the Jacobians A, B, C, and D, and the point a law designed on them runs about
constexpr auto lin = design::linearize(tanks, lower_level, held.operating_point);

// Check the linear model: sampled at kTs its poles are inside the unit circle, and the pump reaches both levels
constexpr auto sampled = discretize(lin.to_state_space(), kTs);
constexpr auto poles = mat::compute_eigenvalues(sampled->A);
static_assert(stability::is_stable(*sampled));
static_assert(stability::is_controllable(lin.to_state_space()));

// An LQI on the lower level, from the continuous linearization and kTs. The pump only fills, 0 to
// 250 cm³/s, and the integrator takes out what the linear model misses away from 30 cm.
static constexpr auto kRes = design::state_feedback(
    lin,
    kTs,
    design::BrysonWeights{.x_max = {5.0, 2.0}, .u_max = {100.0}},
    design::IntegralAction{.integral_max = 20.0},
    design::ActuatorLimits{.lower = {0.0}, .upper = {250.0}}
);

// The law in float, about the trim point: the levels, the reference, and the flow are absolute
static constinit Law<kRes, float> law;

// Each 100 ms: both levels in, the pump's flow out
float pump_tick(float h2_ref, const ColVec<2, float>& levels) {
    return law.step(h2_ref, levels);
}
```

## LTI models

State-space, transfer-function, and zero-pole-gain models, the conversions between them, connections in series, in parallel, and in feedback, discretization, realizations and zeros, and Padé delays.

Its example and every page of LTI models are on its topic page.

## Nonlinear models

Plants written as their equations, in a lambda or a struct, with their Jacobians or without, friction, equilibrium (trim) finding, and linearization at an operating point.

Its example and every page of Nonlinear models are on its topic page.

## Model checks and reduction

Stability, controllability, and observability tests, Gramians, minimal realizations, balanced reduction, and the elimination of chosen states.

Its example and every page of Model checks and reduction are on its topic page.
