# BrysonWeights

Weights an LQ cost by the largest acceptable value of each state or output and of each input, by Bryson's rule.

Header <damp/design/bryson_weights.hpp>, Kind design::kind::GainSpec, Category LQ and MPC specs

## Description

Each weight is one over its tolerance squared: `.x_max` gives $Q = \mathrm{diag}(1/x_{max}^2)$ and `.u_max` gives $R = \mathrm{diag}(1/u_{max}^2)$. The code then reads "2 cm, 5°, 1.5 N·m" where an `LQRCost` would read `Q = diag(2500, 4, 123.5)`, and a reviewer can check the tolerances against the requirements: `state_feedback(plant, kTs, BrysonWeights{.x_max = {0.02, 0.087, 0.5}, .u_max = {1.5}})`.

`.y_max` weighs the outputs `y = C·x + D·u` in place of the states, as MATLAB®'s `lqry` does: $Q = C^\top Q_y C$, $N = C^\top Q_y D$, and $R = R_u + D^\top Q_y D$ with $Q_y = \mathrm{diag}(1/y_{max}^2)$. Give `.x_max` or `.y_max`: both, or neither, does not compile.

A tolerance of +∞ (`damp::numeric_limits<double>::infinity()`) means "don't care": its weight is 0. Every other one must be finite and positive, else the design returns `DesignStatus::bad_weights`. An input at +∞ leaves `R` singular, which a discrete or sampled plant takes (cheap control on that input) and the gain alone of a continuous plant refuses with `DesignStatus::bad_weights`. The design is the one of the `LQRCost` with those weights, bit for bit: the same gain, the same poles, and the same runtime. It means the same on a continuous plant, its weights those of the integral, as on a discrete one, per step.

The counts and the scalar come from the braces, as an `ActuatorLimits`' do: one entry per state (or output) and one per input. A count other than the plant's does not compile. The integrators of an `IntegralAction` take their own tolerance, `IntegralAction::integral_max`.

Note

Compare with MATLAB®'s lqr and lqry, whose documentation gives Bryson's rule for a first Q and R.

## Fields

```cpp
design::BrysonWeights{.x_max = {…}, .y_max = {…}, .u_max = {…}}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.x_max` | `T[NX]` | Largest acceptable value of each state [units of x]; +∞ for none. |
| `.y_max` | `T[NY]` | Largest acceptable value of each output [units of y]; +∞ for none. |
| `.u_max` | `T[NU]` | Largest acceptable value of each input [units of u]; +∞ for none. |

## Designs

- `design::state_feedback` its `spec` argument

## References

- "Applied Optimal Control" (Bryson & Ho, 1975): the weights from the largest acceptable values
