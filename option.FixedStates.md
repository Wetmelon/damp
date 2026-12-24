# FixedStates

Holds the listed states at their `OperatingPoint` values during a trim, as in `FixedStates{0, 2}`.

Header <damp/design/trim.hpp>, Kind design::kind::FixedStates, Category Operating point and trim

## Description

The other states are free, and the trim moves them from their `OperatingPoint` values, its initial guess. Left out (or `FixedStates{}`), no state is fixed. An index that is out of range or listed twice is refused with `DesignStatus::bad_index_lists`.

## Fields

```cpp
design::FixedStates{…}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.states` | `size_t[N]` | Indices of the states held at the point's values, each once. |

## Designs

- `design::trim`
