# StepTrainSpec

Sets a step train's two levels, how long each is held, and how many cycles it runs.

Header <damp/identification/excitation/step_train.hpp>, Category Test signals

## Description

One cycle is `+amplitude` for `hold`, then `-amplitude` for `hold`. The train lasts `2 * cycles * hold`.

## Fields

```cpp
design::StepTrainSpec{.amplitude = …, .hold = …, .cycles = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.amplitude` | `T` | Level A of the command, which alternates between +A and −A [units of u], finite and > 0 (default 1). |
| `.hold` | `T` | Time each level is held [s], finite and > 0 (default 0.1). |
| `.cycles` | `size_t` | Number of cycles, each one +A then −A, ≥ 1 (default 1). |

## Example call

```cpp
constexpr auto kRes = design::step_train(design::StepTrainSpec{.amplitude = …, .hold = …, .cycles = …}, kTs);
```

## Designs

- `design::step_train` its `spec` argument
