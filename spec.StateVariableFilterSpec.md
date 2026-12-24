# StateVariableFilterSpec

Sets a state-variable filter by the frequency of its triple pole.

Header <damp/estimation/state_variable_filter.hpp>, Category Identification specs

## Description

Pass it to `design::state_variable_filter`, as in `design::state_variable_filter({.corner = 20.0}, kTs)`.

## Fields

```cpp
design::StateVariableFilterSpec{.corner = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.corner` | `T` | Frequency of the triple pole [Hz], finite and > 0. The signal is 9 dB down there, and 3 dB down at about half of it. |

## Designs

- `design::state_variable_filter` its `spec` argument
