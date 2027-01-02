# EncoderTrackerSpec

Sets an encoder tracking loop by its bandwidth, critically damped.

Header <damp/encoder/tracker.hpp>, Category Kalman filters and observers

## Description

Pass it to `design::encoder_tracker`. `EncoderTracker::gains()` and `set_gains()` read and retune it at run time. The bandwidth ωn is the loop's double pole, at s = −ωn, as it is an ESO's poles and as ODrive's encoder PLL has it. It is not a −3 dB bandwidth: the velocity estimate's is about 0.64·ωn, and the position estimate's about 2.5·ωn.

## Fields

```cpp
design::EncoderTrackerSpec{.bandwidth = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.bandwidth` | `T` | Bandwidth ωn of the tracking loop, its double pole [rad/s], finite and > 0 (larger is faster and noisier). |

## Example call

```cpp
constexpr auto kRes = design::encoder_tracker(design::EncoderTrackerSpec{.bandwidth = …}, kTs);
```

## Designs

- `design::encoder_tracker` its `spec` argument

## Runtimes

- `EncoderTracker` its `set_gains`
