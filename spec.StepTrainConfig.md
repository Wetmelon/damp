# StepTrainConfig

Sets a step train's two levels, how long each is held, and how many cycles it runs.

Header <damp/estimation/excitation/step_train.hpp>, Category Test signal specs

## Description

One cycle is `+amplitude` for `hold_s`, then `-amplitude` for `hold_s`. The train lasts `2 * cycles * hold_s`.

## Fields

```cpp
design::StepTrainConfig{.amplitude = …, .hold_s = …, .cycles = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.amplitude` | `T` | Level A of the command, which alternates between +A and −A [units of u], finite and > 0 (default 1). |
| `.hold_s` | `T` | Time each level is held [s], finite and > 0 (default 0.1). |
| `.cycles` | `size_t` | Number of cycles, each one +A then −A, ≥ 1 (default 1). |

## Designs

- `design::step_train` its `config` argument
