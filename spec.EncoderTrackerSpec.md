# EncoderTrackerSpec

Sets an encoder tracking loop by its natural frequency, critically damped.

Header <damp/encoder/tracker.hpp>, Category Estimator specs

## Description

Pass it to `design::encoder_tracker`. `EncoderTracker::gains()` and `set_gains()` read and retune it at run time. The loop is critically damped, so ωn is also its double pole, at s = −ωn. It is not a −3 dB bandwidth: the speed estimate's is about 0.64·ωn, and the position estimate's about 2.5·ωn. ODrive calls the same number the encoder PLL's bandwidth.

## Fields

```cpp
design::EncoderTrackerSpec{.natural_frequency = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.natural_frequency` | `T` | Tracking loop's natural frequency ωn, its double pole [rad/s], finite and > 0 (larger is faster and noisier). |

## Designs

- `design::encoder_tracker` its `spec` argument
