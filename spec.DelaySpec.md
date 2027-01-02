# DelaySpec

Sets the time delay that a Padé approximation models.

Header <damp/filters/pade.hpp>, Category Filters

## Description

Pass it to `design::pade_delay_1st` and `design::pade_delay_2nd`, which model the delay as a transfer function in s, for analysis. To delay a signal in the firmware, use a `Delay`. For a delay in the plant that a law is designed for, give the law's design an `InputDelay` or an `OutputDelay`.

## Fields

```cpp
design::DelaySpec{.delay = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.delay` | `T` | [s] The delay, finite and > 0. |

## Example call

```cpp
constexpr auto kRes = design::pade_delay_1st(design::DelaySpec{.delay = …}, kTs);
```

## Designs

- `design::pade_delay_1st` its `spec` argument

- `design::pade_delay_2nd` its `spec` argument
