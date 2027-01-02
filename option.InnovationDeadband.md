# InnovationDeadband

Makes a disturbance observer ignore an innovation smaller than the threshold.

Header <damp/estimation/dob.hpp>, Kind design::kind::InnovationDeadband, Category Kalman filters and observers

## Description

Sensor noise and quantization then do not walk the estimate. Left out, there is no deadband. A threshold that is negative or not finite is refused (`DesignStatus::invalid_parameter`).

## Fields

```cpp
design::InnovationDeadband{.threshold = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.threshold` | `T` | An innovation ν with \|ν\| below this is taken as 0 [units of y], ≥ 0 (default 0: no deadband). |

## Designs

- `design::innovation_dob`
