# InterpolatePosition

Makes an encoder tracker's `position()` return the loop's sub-count estimate, in place of the last reading extrapolated by the velocity.

Header <damp/encoder/tracker.hpp>, Kind design::kind::InterpolatePosition, Category Kalman filters and observers

## Description

The estimate moves smoothly within a count instead of in one-count steps. Use it for a position loop whose gain turns a one-count step into too much torque ripple. The estimate lags the shaft by $a / \omega_{bw}^2$ while the shaft accelerates at $a$, with $\omega_{bw}$ the loop's bandwidth (`EncoderTrackerSpec`). Without this option, `position()` is the last reading plus the velocity estimate times the time since that reading.

## Spelling

```cpp
design::InterpolatePosition{}
```

## Designs

- `design::encoder_tracker`
