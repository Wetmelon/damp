# Estimation

Filters and observers that estimate a plant's state, its disturbances, and its attitude and position from its readings.

An estimator turns the readings you have into the states a law needs: a speed from an encoder, a load that no sensor reads, an attitude from an IMU. Each is designed once, from a model and its noise or a bandwidth, and ticks on the target with the same calls: `predict(u)` carries the estimate over the period with the input the plant receives, `update(y)` corrects it with the reading taken at the period's end, and `step(y, u)` does both.

For a linear plant read at a fixed rate, `design::kalman` gives a constant gain from the noise, and `design::observer` one that places the error poles or that you give. Both run on `FixedGainObserver`, at two matrix-vector products a step. Where the gain cannot be constant, because a reading's noise or C changes, sensors arrive at their own rates, or the estimate starts uncertain, run the same Kalman design on `KalmanFilter`, which propagates the covariance each tick.

A nonlinear plant near one operating point takes `design::kalman` on its `design::linearize`, and far from any one point an `ExtendedKalmanFilter` or an `UnscentedKalmanFilter` on the model itself. An estimate that must stay inside limits, such as a level ≥ 0 or a charge in [0, 1], takes `design::mhe`, which fits a window of readings as a QP. To cancel a disturbance, give the Kalman design a disturbance model; beside a loop you already have, use `design::eso` (no model past the order and the input's gain), `design::dob` (on a nominal plant), or `design::innovation_dob` (on your own model's prediction). Speed from encoder counts is `design::encoder_tracker`.

Attitude and navigation estimates an orientation from an IMU, with or without a magnetometer: the complementary, Mahony, and Madgwick filters on a gain, and the error-state Kalman filters on the sensors' noise, all in NED by default and started at the readings' orientation with `align_orientation`. Its inertial navigator adds a position and a velocity, corrected by GNSS fixes, which `ned_from_geodetic` places in meters about an origin, and by headings, velocities, and poses.

- Kalman filters and observers: Kalman filters, linear, extended, and unscented, fixed-gain observers, moving-horizon estimation, extended-state and disturbance observers, encoder velocity tracking, and exact differentiation. (9 functions, 11 runtimes, 2 pages of blocks)

- Attitude and navigation: Orientation from an IMU with or without a magnetometer, strapdown inertial navigation with aiding, and the navigation frames, a heading, an initial orientation, and GNSS coordinates in them. (6 functions, 5 runtimes, 2 pages of blocks)

## Kalman filters and observers

Kalman filters, linear, extended, and unscented, fixed-gain observers, moving-horizon estimation, extended-state and disturbance observers, encoder velocity tracking, and exact differentiation.

Its example and every page of Kalman filters and observers are on its topic page.

## Attitude and navigation

Orientation from an IMU with or without a magnetometer, strapdown inertial navigation with aiding, and the navigation frames, a heading, an initial orientation, and GNSS coordinates in them.

Its example and every page of Attitude and navigation are on its topic page.
