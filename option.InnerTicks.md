# InnerTicks

Sets the number of inner-loop ticks per outer-loop tick, as in `InnerTicks{10}`.

Header <damp/design/close_loop.hpp>, Kind design::kind::InnerTicks, Category Closed inner loops

## Description

This is a count, not a time. The closed-loop model is at that many inner periods, with the outer command held over those inner ticks. The two loops do the same at run time, so the model is exact. Without this option, the outer loop runs at the inner period.

## Fields

```cpp
design::InnerTicks{.per_outer_tick = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.per_outer_tick` | `size_t` | Inner-loop ticks per outer-loop tick, at least 1 (default 1); 0 is refused with `invalid_parameter`. |

## Designs

- `design::close_loop`
