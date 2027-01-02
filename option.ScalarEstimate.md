# ScalarEstimate

Makes a complementary filter blend one measurement with its rate, in place of an orientation from an accelerometer and a gyroscope.

Header <damp/estimation/sensor_fusion.hpp>, Kind design::kind::ComplementaryEstimate, Category Attitude and navigation

## Description

The design deploys as `ComplementaryFilter<T, T>`, whose `step(measurement, rate, dt)` estimates one scalar, such as a tilt about one axis, or an altitude from a barometer and a climb rate.

## Spelling

```cpp
design::ScalarEstimate{}
```

## Designs

- `design::complementary`
