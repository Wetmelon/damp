# Timeout

Sets the maximum duration a relay-feedback experiment may run before failing.

Header <damp/identification/relay_autotune.hpp>, Kind design::kind::Timeout, Category System identification

## Description

If the limit cycle has not settled within `seconds`, the experiment fails: `RelayAutotuner::step()` reports `RelayAutotuneStatus::Failed`. The default is 30 s. The design refuses a value that is not finite and positive with `DesignStatus::invalid_parameter`.

## Fields

```cpp
design::Timeout{.seconds = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.seconds` | `T` | Maximum experiment duration before failure [s], > 0 (default 30). |

## Designs

- `design::relay_test`
