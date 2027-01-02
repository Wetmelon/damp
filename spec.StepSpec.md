# StepSpec

Sets a step's level, how long it is held, and when the plant's output counts as settled.

Header <damp/identification/excitation/step.hpp>, Category Test signals

## Description

The step is timed when `settle_rate_tol` is 0, the default: it ends after `min_hold`. With a `settle_rate_tol` above 0 it ends when the plant's output has settled. The output, given to `Step::observe(y)` each tick, counts as settled once $|dy/dt|$ has stayed within the tolerance for `confirm_time`, counted from `min_hold` on. If it never settles, the step ends at `max_hold`.

`max_hold` must be at least `min_hold` on a timed step too. Raise both for a hold longer than the default 10 s.

## Fields

```cpp
design::StepSpec{.amplitude = …, .min_hold = …, .max_hold = …, .settle_rate_tol = …, .confirm_time = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.amplitude` | `T` | Level of the command [units of u], finite (default 1). |
| `.min_hold` | `T` | Shortest hold [s], > 0 (default 0.1): the whole step when `settle_rate_tol` is 0. |
| `.max_hold` | `T` | Longest hold [s], ≥ `min_hold` (default 10): when a step whose output has not settled ends. |
| `.settle_rate_tol` | `T` | Largest \|dy/dt\| that counts as settled [units of y per s], ≥ 0; 0 (default) is a timed step. |
| `.confirm_time` | `T` | Time \|dy/dt\| must stay within the tolerance [s], ≥ 0 (default 0.05). |

## Example call

```cpp
constexpr auto kRes = design::step(design::StepSpec{.amplitude = …, .min_hold = …, .max_hold = …, .settle_rate_tol = …, .confirm_time = …}, kTs);
```

## Designs

- `design::step` its `spec` argument
