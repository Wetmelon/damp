# JordanPoles

Places the closed-loop poles in a Jordan structure you give, and optimizes the free eigenvectors of several inputs for a chosen objective.

Header <damp/design/poles.hpp>, Kind design::kind::GainSpec, Category State feedback

## Description

`Poles` picks the least defective structure itself. Use `JordanPoles` to give the structure (a chain where separate eigenvectors would do, for a smaller gain), or to optimize another objective: `JordanPoles{.blocks = {JordanBlock{-2.0, 2}, JordanBlock{-5.0}}}`. The blocks' sizes add up to the number of poles the design places. The design checks the sum when it runs (`invalid_parameter` otherwise). The poles are in the same time domain as those of `Poles`. With one input the gain is unique, so the only structure is one block per distinct pole.

With several inputs, a pole takes at most one block per input. The sizes a plant admits follow from its controllability indices, the lengths of the chains of states its inputs drive (Rosenbrock's theorem). The longest block at each pole, added over the poles, is at least the largest index. The two longest at each, added the same way, are at least the sum of the two largest indices, and so on. A plant with the indices 3 and 1 admits a block of 3 and one of 1 at a pole, or one block of 4, but not two blocks of 2. A structure the plant does not admit is refused with `not_placeable`, whatever the units of its states.

`ConditionNumber` and `DepartureFromNormality` are searches. They start from the `Separated` eigenvectors and minimize $w R + (1 - w)\|K\|_F^2$, where $R$ is the objective and $w$ is `.objective_weight`. A weight below 1 trades the objective for a smaller gain, and 0 gives the smallest gain the search finds. `Separated` has no search to weight, so it takes a weight of 1 only. Both terms are measured in the plant's own units.

Each `JordanBlock` gives a pole, `.eigenvalue`, and the length of its chain, `.size` (1 by default). `.objective` is a `JordanObjective`: `Separated` (the default), `ConditionNumber`, or `DepartureFromNormality`.

A search stops at a local minimum or after 200 steps. `DepartureFromNormality` with six states or more often takes all 200, and then ends short of its minimum, typically by a few percent. The poles are placed exactly either way, so the design succeeds. To compare two choices, read the result: `K.norm()` is the size of the gain, and $\|A - BK\|_F^2 - \sum|e_i|^2$ is the departure, squared. A search costs far more constant evaluation than `Separated`.

## Fields

```cpp
design::JordanPoles{.blocks = {…}, .objective = …, .objective_weight = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.blocks` | `JordanBlock<T>[NB]` | Jordan blocks whose sizes sum to the placed pole count. |
| `.objective` | `JordanObjective` | Says what the free eigenvectors of several inputs are spent on: Separated (default, as Poles), or a search for the lowest `ConditionNumber` or `DepartureFromNormality`. |
| `.objective_weight` | `T` | Weights the searched objective by w against (1 − w)·‖K‖², w in [0, 1]: at 1 (default) the gain's size is not penalized, at 0 only the gain's size counts. |

## Example call

```cpp
constexpr auto kRes = design::state_feedback(sys, kTs, design::JordanPoles{.blocks = {…}, .objective = …, .objective_weight = …});
```

## Designs

- `design::state_feedback` its `spec` argument

## References

- "State-Space and Multivariable Theory" (Rosenbrock, 1970)
- "A unified method for optimal arbitrary pole placement" (Schmid, Ntogramatzidis, Nguyen & Pandey, 2014), Automatica 50(8)
