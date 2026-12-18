# Models

Linearization at an operating point, equilibrium (trim) finding, model reduction, and Padé delays.

## Designs

| Design | What it does |
| --- | --- |
| `linearize` | Linearizes a nonlinear model about an operating point, to give a design its linear plant. |
| `trim` | Finds the state and input at which a nonlinear model rests, as an operating point to linearize it about. |
| `minreal` | Reduces a model to a minimal realization, without the modes that its inputs cannot move or its outputs do not show. |
| `balanced_reduction` | Reduces a stable model to `NR` states, the ones that carry the most from input to output. |
| `eliminate_states` | Eliminates chosen states of a model, such as a motor's fast electrical pole, and keeps the others physical. |

## More functions

| Function | What it does |
| --- | --- |
| `minreal_zpk` | Cancels the zeros of a zero-pole-gain model that match one of its poles. |
| `balanced_realization` | Transforms a stable model to balanced coordinates, where each state is as controllable as it is observable. |
| `hankel_singular_values` | Computes the Hankel singular values of a stable model, which measure how much each balanced state carries from input to output. |
| `pade_delay_1st` | Approximates a time delay by a first-order rational transfer function (Padé). |
| `pade_delay_2nd` | Approximates a time delay by a second-order rational transfer function (Padé). |

## Options

| Option | What it does |
| --- | --- |
| `JacobianStep` |  |
| `RestTolerance` |  |
| `FixedStates` |  |
| `FixedInputs` |  |
| `StateDerivative` |  |

## Specs

| Spec | What it does |
| --- | --- |
| `DelaySpec` | Sets the time delay that a Padé approximation models. |

These are the ones only this topic's designs take. The rest are under options and specs.
