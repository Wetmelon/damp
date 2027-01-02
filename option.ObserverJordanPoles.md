# ObserverJordanPoles

Places a filter's error poles with a chosen Jordan structure, and spends the freedom of several readings on a chosen objective.

Header <damp/estimation/observer.hpp>, Kind design::kind::ObserverPoles, Category Kalman filters and observers

## Description

It is the dual of `JordanPoles`, and is taken wherever `ObserverPoles` is: `design::observer(plant, kTs, ObserverJordanPoles{.blocks = {JordanBlock{-30.0, 2}, JordanBlock{-40.0}}})`. The blocks' sizes must add up to the number of poles `ObserverPoles` would list: the plant's states plus the disturbance model's. The design checks the sum (`invalid_parameter` otherwise). The poles are in the same time domain as those of `ObserverPoles`. A pole takes at most one block per reading, and the blocks' sizes are held against the model's observability indices, as those of `JordanPoles` are against the controllability indices. The delay states take their poles at 0, in the least defective structure.

The structure and the objective are those of the predictor error (A − L·C). The error after an update, (I − M·C)·A, has the same eigenvalues and the same structure.

## Fields

```cpp
design::ObserverJordanPoles{.blocks = {…}, .objective = …, .objective_weight = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.blocks` | `JordanBlock<T>[NB]` | The Jordan blocks; their sizes add up to the number of error poles placed. |
| `.objective` | `JordanObjective` | Says what the freedom of several readings is spent on: Separated (the default, as `ObserverPoles` places), or a search for the lowest `ConditionNumber` or `DepartureFromNormality`. |
| `.objective_weight` | `T` | Weight of a searched objective, in [0, 1]; the rest weights the predictor gain's size ‖L‖² (1, the default, leaves the gain's size free). |

## Example call

```cpp
constexpr auto kRes = design::observer(sys, kTs, design::ObserverJordanPoles{.blocks = {…}, .objective = …, .objective_weight = …});
```

## Designs

- `design::mpc`

In place of a `KalmanNoise`, the same filter on the same model with its gain placed. List one error pole per plant state and per disturbance state. The delay states take theirs at 0. A disturbance model's `.walk` is not read, only checked for its size.

- `design::observer` its `spec` argument

- `design::state_feedback`

In place of a `KalmanNoise`, the same filter on the same model with its gain placed. The poles are those of its error dynamics `(I − M·C)·A`, the same as those of `A − L·C` with `L = A·M`. List one per plant state and per disturbance state. The delay states take theirs at 0. It goes with any spec of the law's gain.
