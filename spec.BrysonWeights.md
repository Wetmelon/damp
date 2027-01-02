# BrysonWeights

Weights the cost of an LQ gain or an MPC by the largest acceptable value of each signal, by Bryson's rule.

Header <damp/design/bryson_weights.hpp>, Kind design::kind::BrysonWeights, Category State feedback

## Description

Each weight is one over its tolerance squared. The code then reads "2 cm, 5°, 1.5 N·m" where a cost would read `diag(2500, 4, 123.5)`, and a reviewer can check the tolerances against the requirements. It takes the place of the cost in the design call, and the design is the one of that cost with these weights, bit for bit:

```cpp
// An LQ gain: x = [position, angle, speed], u = torque
constexpr auto kGain = design::state_feedback(plant, kTs, design::BrysonWeights{.x_max = {0.02, 0.087, 0.5}, .u_max = {1.5}});

// An MPC: y = position, u = voltage, its moves at most 50 V/s
constexpr auto kPlan = design::mpc<30, 6>(plant, kTs, design::BrysonWeights{.y_max = {0.02}, .u_max = {6.0}, .du_max = {50.0}});
```

| Field | `design::state_feedback`, an `LQRCost` | `design::mpc`, an `MPCCost` |
| --- | --- | --- |
| `.x_max` | $ Q = \mathrm{diag}(1/x_{max}^2) $ | does not compile: weigh an output that reads the state |
| `.y_max` | in place of `.x_max`: $ Q = C^\top Q_y C $, $ N = C^\top Q_y D $, and $ R = R_u + D^\top Q_y D $, as MATLAB®'s `lqry` | $ Q_y = \mathrm{diag}(1/y_{max}^2) $ |
| `.u_max` | $ R = \mathrm{diag}(1/u_{max}^2) $ | $ R_u = \mathrm{diag}(1/u_{max}^2) $ |
| `.du_max` | does not compile: an LQ gain's cost has no moves | $ R_{\Delta u} = \mathrm{diag}(1/\Delta u_{max}^2) $ |

Give `.x_max` or `.y_max`: both, or neither, does not compile. Every signal is weighed by its distance from its target, on both designs. The target of an input is the steady input that holds the reference, or on a regulator 0, or the operating point's u. These are weights, not limits: an `ActuatorLimits` bounds the command.

A field left out weighs nothing, and so does a tolerance of +∞ (`damp::numeric_limits<double>::infinity()`): "don't care". Every other tolerance is finite and positive, else the design returns `DesignStatus::bad_weights`. What a design needs of its cost, it needs of these weights:

- An input without a weight leaves `R` singular, which a discrete or sampled plant takes (cheap control on that input) and the gain alone of a continuous plant refuses with `bad_weights`.

- A `.y_max` with an `InputDelay` on a plant whose D is not 0 is refused by `design::state_feedback` (`bad_weights`): y then depends on the delayed input, which its cost on the state and the command cannot weigh.

- An MPC's DARE terminal cost, the default, needs a finite `.u_max` or `.du_max` on every input, and without a `.u_max` the outputs with a finite `.y_max` must see every input at steady state (`bad_weights` otherwise). Its `Rdu` is 0 without a `.du_max`, not the identity that `MPCCost` defaults to. A `TerminalCost` takes its own weight on the last step, or these outputs' weights when its `Qy` is left out.

The time base is the cost's. On a discrete plant the weights are per step, and `.du_max` is the largest acceptable move per step. On a continuous plant they are the weights of the integral, and `.du_max` is the largest acceptable rate, per second.

The counts and the scalar come from the braces, as an `ActuatorLimits`' do: one entry per state or output, and one per input. A count other than the plant's does not compile. The integrators of an `IntegralAction` take their own tolerance, `IntegralAction::integral_max`, and an MPC's soft limits their price in a `SlackWeight`.

Note

Compare with MATLAB®'s lqr and lqry, whose documentation gives Bryson's rule for a first Q and R, and with its `mpc` `ScaleFactor`, which divides each signal by its span before the weights apply.

## Fields

```cpp
design::BrysonWeights{.x_max = {…}, .y_max = {…}, .u_max = {…}, .du_max = {…}}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.x_max` | `T[NX]` | Largest acceptable distance of each state from its target [units of x]; +∞ for none. |
| `.y_max` | `T[NY]` | Largest acceptable error of each output [units of y]; +∞ for none. |
| `.u_max` | `T[NU]` | Largest acceptable distance of each input from its target, the steady input that holds the reference [units of u]; +∞ for none. |
| `.du_max` | `T[NDU]` | Largest acceptable move of each input: per step [units of u], a rate on a continuous plant [units of u/s]; +∞ for none. |

## Designs

- `design::mpc` its `cost` argument

- `design::nmpc` its `cost` argument

- `design::state_feedback` its `spec` argument

## References

- "Applied Optimal Control" (Bryson & Ho, 1975): the weights from the largest acceptable values
