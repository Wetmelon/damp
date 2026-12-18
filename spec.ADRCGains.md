# ADRCGains

Specifies a linear ADRC law by its controller bandwidth ωc, observer bandwidth ωo, and plant input gain b₀.

Header <damp/controllers/adrc.hpp>, Category Single-loop specs

## Description

Passed to `design::adrc`, for example `design::adrc<2>({.wc = 10.0, .wo = 50.0, .b0 = 1.0}, Ts)`, stored in `ADRCResult::gains`, and retuned at run time with `ADRCController::gains()` and `set_gains()`.

## Fields

```cpp
design::ADRCGains{.wc = …, .wo = …, .b0 = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.wc` | `T` | Controller bandwidth ωc [rad/s], > 0. |
| `.wo` | `T` | Observer bandwidth ωo [rad/s], > 0 (as in `design::eso`). |
| `.b0` | `T` | Plant input gain b₀ in y⁽ⁿ⁾ = f + b₀u, finite and nonzero (< 0 for a reverse-acting plant, as in `design::eso`). |

## Designs

- `design::adrc` its `gains` argument
