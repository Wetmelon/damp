# Nonlinear models

Plants written as their equations, in a lambda or a struct, with their Jacobians or without, friction, equilibrium (trim) finding, and linearization at an operating point.

A nonlinear plant is a lambda or a struct whose `operator()(x, u)` returns ẋ as a `ColVec`, a `Dynamics`, with a measurement y = h(x, u) in the same shape, a `Measurement` (Dynamics, measurements, and friction). A struct may carry its own Jacobians in a member `jacobian(x, u)`; without one, every design and filter takes central differences. The extended and unscented Kalman filters and the simulators take the same model object, so you write the model once.

Friction is a model too, on the same page: `stribeck_force` gives the steady friction of a `FrictionParams` (Coulomb, viscous, and Stribeck) at a speed, and `LuGre` runs the dynamic model, with presliding and breakaway as well as steady sliding, as the plant in a simulation or as feedforward on the target. `design::fit_friction`, under Identification, fits the parameters from a speed sweep.

`design::trim` finds where the plant rests, with chosen states or inputs held (`FixedStates`, `FixedInputs`) or outputs at targets, and `design::linearize` takes its Jacobians there. Pass the linearization to a design as its plant, and the law runs about the trim point: its readings, references, and commands are absolute, and it holds the point's input where the plant rests (`OperatingPoint`). A linearization holds near its point. Far from any one point, an `ExtendedKalmanFilter` or an `UnscentedKalmanFilter` runs on the model itself.

## Example

```cpp
// A control valve's stem: an actuator's force u [N] against a return spring that stiffens as it
// compresses, through the friction of the packing around the stem. x = [position [m], speed [m/s]].
constexpr double kTs = 1e-3;       // [s]
constexpr double kMass = 2.0;      // [kg] the stem and the plug
constexpr double kSpring = 2e4;    // [N/m] the spring's rate at rest
constexpr double kHardening = 5e7; // [N/m³] its force is k·x + k₃·x³

// The packing: 40 N while it slides, 60 N to break it away, and its bristles' stiffness and damping
constexpr FrictionParams kPacking{.Fc = 40.0, .Fs = 60.0, .vs = 1e-3, .Fv = 500.0, .sigma0 = 1e6, .sigma1 = 1000.0};

// The stem as a struct, ẋ = f(x, u), with its Jacobians, which every design and filter then uses in
// place of finite differences. The model holds the packing's viscous part, the part that is linear.
struct Stem {
    constexpr ColVec<2> operator()(const ColVec<2>& x, const ColVec<1>& u) const {
        const double spring = (kSpring * x[0]) + (kHardening * x[0] * x[0] * x[0]);
        return ColVec{x[1], (u[0] - spring - (kPacking.Fv * x[1])) / kMass};
    }
    constexpr DynamicsJacobian<2, 1> jacobian(const ColVec<2>& x, const ColVec<1>&) const {
        const double stiffness = kSpring + (3.0 * kHardening * x[0] * x[0]);
        return {.A = {{0.0, 1.0}, {-stiffness / kMass, -kPacking.Fv / kMass}}, .B = {{0.0}, {1.0 / kMass}}};
    }
};

// Trim: the force that holds the stem still at 12 mm. FixedStates{0} holds the position at the
// point's value; the trim finds the speed and the force, from a guess of 0 N.
constexpr auto held = design::trim(Stem{}, design::OperatingPoint{.x = {0.012, 0.0}, .u = {0.0}}, design::FixedStates{0});

// Linearize there. The spring is twice as stiff at 12 mm as at rest, so the linear stem's natural
// frequency, √(stiffness/m), is 144 rad/s there and 100 rad/s at rest: a linear model holds near its point.
constexpr auto lin = design::linearize(Stem{}, held.operating_point);
constexpr auto modes = mat::compute_eigenvalues(lin.A);

// The whole packing, breakaway included, which no linear model holds: LuGre, in float on the target
static constinit LuGre packing{kPacking.as<float>()};

// Each 1 ms, as feedforward for a position loop: the force that holds the stem at 12 mm, and the force
// the packing takes when the stem moves at v_ref
float stem_feedforward(float v_ref) {
    return static_cast<float>(held.operating_point.u[0]) + packing.step(v_ref, static_cast<float>(kTs));
}
```

## Designs

| Design | What it does |
| --- | --- |
| `trim` | Finds the state and input at which a nonlinear model rests, as an operating point to linearize it about. |
| `linearize` | Linearizes a nonlinear model about an operating point, to give a design its linear plant. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `LuGre` | Runs a dynamic friction model, with presliding and breakaway as well as steady sliding. |

## Blocks

| Block | What it does |
| --- | --- |
| Dynamics, measurements, and friction | Names the shapes of a nonlinear model: Dynamics ẋ = f(x, u) and Measurement y = h(x, u), with their Jacobians. Marks a nonlinear model as discrete with `DiscreteModel`, and says how the filters and designs step and differentiate a continuous one. Models friction: the static Stribeck curve and the dynamic `LuGre` model. |

## Options

| Option | What it does |
| --- | --- |
| `JacobianStep` | Sets the relative step of the central differences that `design::linearize` and `design::trim` take for a Jacobian. |
| `RestTolerance` | Widens what a design accepts as rest: the drift \|ẋᵢ\| allowed per state, and the error allowed per output from 0 or from a trim's target. |
| `FixedStates` | Holds the listed states at their `OperatingPoint` values during a trim, as in `FixedStates{0, 2}`. |
| `FixedInputs` | Holds the listed inputs at their `OperatingPoint` values during a trim, as in `FixedInputs{0}`. |
| `StateDerivative` | Gives the state derivative ẋ that a trim solves for, such as a steady climb or a constant drift, in place of rest (ẋ = 0). |

These are the ones only designs of Models take. The rest are under options and specs.
