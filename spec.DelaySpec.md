# DelaySpec

Sets the time delay that a Padé approximation models.

Header <damp/filters/pade.hpp>, Category Filter specs

## Fields

```cpp
design::DelaySpec{.delay = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.delay` | `T` | [s] The delay, finite and > 0. |

## Designs

- `design::pade_delay_1st` its `spec` argument

- `design::pade_delay_2nd` its `spec` argument
