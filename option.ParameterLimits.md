# ParameterLimits

Keeps an estimator's parameters θ inside bounds, one pair per parameter, after each update.

Header <damp/identification/rls.hpp>, Kind design::kind::ParameterLimits, Category Limits

## Description

Use it for a bound the physics gives, such as a positive mass or a pole inside the unit circle. An estimate from poorly excited data may not respect such a bound on its own. Write each end as a number for one parameter, or as a flat brace list with one entry per parameter, as in `ActuatorLimits`: `ParameterLimits{.lower = {0.0, -1.0}, .upper = {10.0, 1.0}}`. An end you leave out is unbounded, and without this option `θ` is unbounded. The initial estimate `θ₀` is projected into the same box. The runtime reads the box with `parameter_limits()` and moves it with `set_limits()`. A number of entries other than `NP` does not compile. An end that is NaN or ±Inf, or a lower end above its upper one, fails the design with `DesignStatus::invalid_parameter`.

## Fields

```cpp
design::ParameterLimits{.lower = …, .upper = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.lower` | `detail::EndField<NP, T>` | Lower bound per parameter [units of θ]; unbounded if omitted. |
| `.upper` | `detail::EndField<NP, T>` | Upper bound per parameter [units of θ]; unbounded if omitted. |

## Designs

- `design::first_order_plant_estimator`

The box on `θ = (a, b)`, as in `design::rls`. Use it to keep the discrete pole `a` inside (0, 1), for example.

- `design::parameter_estimator`

The box that θ is clamped into after each reading taken, and at the start. Keep a parameter that the model divides by above 0, such as a mass.

- `design::rls`

The box `θ` is projected into after each update. The initial `θ₀` is projected into it too. A complex `RLS` projects nothing and has no `parameter_limits()`.
