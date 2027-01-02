# OrientationEstimate

Makes a complementary filter estimate an orientation from an accelerometer and a gyroscope.

Header <damp/estimation/sensor_fusion.hpp>, Kind design::kind::ComplementaryEstimate, Category Attitude and navigation

## Description

This is the default of `design::complementary`. The design deploys as `ComplementaryFilter<T>`, whose tick is `step(accel, gyro, dt)`.

## Spelling

```cpp
design::OrientationEstimate{}
```

## Designs

- `design::complementary`
