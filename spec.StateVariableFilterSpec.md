# StateVariableFilterSpec

Sets a state-variable filter by its cutoff, the frequency of its triple pole.

Header <damp/identification/state_variable_filter.hpp>, Category System identification

## Description

Pass it to `design::state_variable_filter`, as in `design::state_variable_filter({.cutoff = 20.0}, kTs)`.

## Fields

```cpp
design::StateVariableFilterSpec{.cutoff = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.cutoff` | `T` | Frequency of the triple pole [Hz], finite and > 0. The signal is 9 dB down there, and 3 dB down at about half of it. |

## Example call

```cpp
constexpr auto kRes = design::state_variable_filter(design::StateVariableFilterSpec{.cutoff = …}, kTs);
```

## Designs

- `design::state_variable_filter` its `spec` argument
