# EncoderTrackerSpec

Sets an encoder tracking loop by its bandwidth.

Header <damp/encoder/tracker.hpp>, Category Estimator specs

## Description

Pass it to `design::encoder_tracker`. `EncoderTracker::gains()` and `set_gains()` read and retune it at run time.

## Fields

```cpp
design::EncoderTrackerSpec{.bandwidth = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.bandwidth` | `T` | Tracking loop's double pole ωbw [rad/s], finite and > 0 (critically damped; larger is faster and noisier). |

## Designs

- `design::encoder_tracker` its `spec` argument
