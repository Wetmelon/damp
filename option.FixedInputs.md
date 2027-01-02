# FixedInputs

Holds the listed inputs at their `OperatingPoint` values during a trim, as in `FixedInputs{0}`.

Header <damp/design/trim.hpp>, Kind design::kind::FixedInputs, Category Operating point and trim

## Description

The other inputs are free, and the trim moves them from their `OperatingPoint` values, its initial guess. Left out (or `FixedInputs{}`), no input is fixed. An index that is out of range or listed twice is refused with `DesignStatus::bad_index_lists`.

## Fields

```cpp
design::FixedInputs{…}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.inputs` | `size_t[N]` | Indices of the inputs held at the point's values, each once. |

## Designs

- `design::trim`
