# StepConfig

Sets a step's level, how long it is held, and when the plant's output counts as settled.

Header <damp/estimation/excitation/step.hpp>, Category Test signal specs

## Description

The step is timed when `settle_rate_tol` is 0, the default: it ends after `min_hold_s`. With a `settle_rate_tol` above 0 it ends when the plant's output has settled. The output, given to `Step::observe(y)` each tick, counts as settled once $|dy/dt|$ has stayed within the tolerance for `settle_confirm_s`, counted from `min_hold_s` on. If it never settles, the step ends at `max_hold_s`.

`max_hold_s` must be at least `min_hold_s` on a timed step too. Raise both for a hold longer than the default 10 s.

## Fields

```cpp
design::StepConfig{.amplitude = …, .min_hold_s = …, .max_hold_s = …, .settle_rate_tol = …, .settle_confirm_s = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.amplitude` | `T` | Level of the command [units of u], finite (default 1). |
| `.min_hold_s` | `T` | Shortest hold [s], > 0 (default 0.1): the whole step when `settle_rate_tol` is 0. |
| `.max_hold_s` | `T` | Longest hold [s], ≥ min_hold_s (default 10): when a step whose output has not settled ends. |
| `.settle_rate_tol` | `T` | Largest \|dy/dt\| that counts as settled [units of y per s], ≥ 0; 0 (default) is a timed step. |
| `.settle_confirm_s` | `T` | Time \|dy/dt\| must stay within the tolerance [s], ≥ 0 (default 0.05). |

## Designs

- `design::step` its `config` argument
