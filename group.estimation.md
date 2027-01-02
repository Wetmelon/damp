# Estimation

Estimate what you cannot measure: a plant's states, the load on it, or its attitude and position.

## Overview

An estimator turns the readings you have into the states a law needs: a speed from an encoder, a load that no sensor reads, an attitude from an IMU. Each is designed once, from a model and its noise, a bandwidth, or a gain, and ticks on the target.

| What you want to estimate | Topic |
| --- | --- |
| The states of a plant you have a model of, a load on it, or a speed from a position | Kalman filters and observers, whose table says which estimator to use |
| An orientation from an IMU, or a position and a velocity from an IMU and GNSS fixes | Attitude and navigation, whose table says which filter to use |
| A plant's parameters, such as an inertia, while its loop runs | Adaptive control |

A law with an estimator inside, such as an LQG, needs no separate design: give `design::state_feedback` or `design::mpc` the noise, the poles, or the gain as an option.

## Topics

- Kalman filters and observers: Estimate a plant's states and the load on it from noisy readings: Kalman filters for linear and nonlinear plants, observers, moving-horizon estimation, disturbance observers, and speed from an encoder. (8 functions, 12 runtimes, 2 pages of blocks)

- Attitude and navigation: Orientation from an IMU, with or without a magnetometer, and position and velocity from an IMU and GNSS. (6 functions, 6 runtimes, 2 pages of blocks)

## Kalman filters and observers

Estimate a plant's states and the load on it from noisy readings: Kalman filters for linear and nonlinear plants, observers, moving-horizon estimation, disturbance observers, and speed from an encoder.

Its example and every page of Kalman filters and observers are on its topic page.

## Attitude and navigation

Orientation from an IMU, with or without a magnetometer, and position and velocity from an IMU and GNSS.

Its example and every page of Attitude and navigation are on its topic page.
