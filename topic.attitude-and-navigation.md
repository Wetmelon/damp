# Attitude and navigation

Orientation from an IMU with or without a magnetometer, and strapdown inertial navigation with aiding.

## Designs

| Design | What it does |
| --- | --- |
| `complementary` | Designs a complementary filter, which fuses a rate with a reading of the same quantity. |
| `madgwick` | Designs a Madgwick filter, which estimates an orientation from a gyroscope, an accelerometer, and a magnetometer. |
| `mahony` | Designs a Mahony filter, which estimates an orientation and corrects the gyroscope's bias from a gyroscope, an accelerometer, and a magnetometer. |
| `eskf_imu` | Designs an attitude filter for an IMU without a magnetometer, which estimates an orientation and the gyroscope's bias with their covariance. |
| `eskf_marg` | Designs an attitude filter for an IMU with a magnetometer, which estimates an orientation and the gyroscope's bias with their covariance. |
| `ins_eskf` | Designs the filter of a strapdown inertial navigator, which estimates position, velocity, orientation, and the IMU's biases. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `ComplementaryFilter` | Fuses a rate that drifts with an absolute reading that is noisy, to estimate an orientation or one scalar. |
| `MadgwickFilter` | Runs a Madgwick filter, which estimates an orientation from a gyroscope, an accelerometer, and a magnetometer by gradient descent. |
| `MahonyFilter` | Runs a Mahony filter, which estimates an orientation and corrects the gyroscope's bias from a gyroscope, an accelerometer, and a magnetometer. |
| `ESKFOrientationFilter` | Runs an error-state Kalman filter that estimates an orientation and the gyroscope's bias from an IMU, with or without a magnetometer. |
| `InsNavigator` | Runs a strapdown inertial navigator, which estimates position, velocity, orientation, and the IMU's biases from an IMU and aiding readings. |

## Blocks

| Block | What it does |
| --- | --- |
| Strapdown mechanization | Integrates IMU samples into an attitude, a velocity, and a position (strapdown mechanization), in NED or ENU. |

## Options

| Option | What it does |
| --- | --- |
| `OrientationEstimate` | Makes a complementary filter estimate an orientation from an accelerometer and a gyroscope. |
| `ScalarEstimate` | Makes a complementary filter blend one measurement with its rate, in place of an orientation from an accelerometer and a gyroscope. |

## Specs

| Spec | What it does |
| --- | --- |
| `ComplementarySpec` | Sets a complementary filter's crossover by its time constant τ, where the rate hands over to the reading. |
| `MadgwickSpec` | Sets a Madgwick filter's gain from its gyroscope's measurement error. |
| `MadgwickGains` | Gives the gain β of a Madgwick filter directly. |
| `MahonyGains` | Sets the proportional and integral gains of a Mahony filter, which act on the orientation error. |
| `AttitudeNoise` | Gives an attitude filter the noise of its gyroscope, accelerometer, and magnetometer, and its initial uncertainty. |
| `InsNoise` | Gives an inertial navigator the noise of its IMU and of a position reading, and its initial uncertainty. |

These are the ones only this topic's designs take. The rest are under options and specs.
