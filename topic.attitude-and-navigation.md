# Attitude and navigation

Orientation from an IMU, with or without a magnetometer, and position and velocity from an IMU and GNSS.

## Overview

An attitude filter estimates an orientation from an IMU. The gyroscope's rates carry it from one sample to the next, and drift; the accelerometer, which reads gravity at rest, corrects roll and pitch; a magnetometer corrects the heading. Each filter is designed once, from a gain or from the sensors' noise, and its `step` takes the readings with the time since the last one, so no design holds a sample time.

Which to use depends on the IMU and the budget:

| What you have | What to use |
| --- | --- |
| A tilt to find, on the smallest budget | `design::complementary`, which blends the gyroscope with the accelerometer at one crossover τ |
| One reading and its rate, such as a barometer's altitude and a climb rate | `design::complementary` with `ScalarEstimate` |
| A 6-axis IMU (a gyroscope and an accelerometer) or a 9-axis one (with a magnetometer), and a gyroscope whose bias drifts | `design::mahony`, a proportional and an integral gain, whose integral learns the bias |
| The same IMU, and one gain to set | `design::madgwick`, one gain β and no bias |
| The sensors' noise, or a covariance to report | `design::eskf_imu` (6-axis) or `design::eskf_marg` (9-axis), an error-state Kalman filter of the orientation and the gyroscope's bias |
| A position and a velocity to find too | `design::ins_eskf`, a 15-state filter that integrates the IMU and corrects with GNSS positions, velocities, headings, or poses as they arrive |
| The same, with GNSS fixes that arrive 50 to 200 ms late | `DelayedINSNavigator`, which applies each one at the time it was taken |

Mahony and Madgwick cost a few vector operations a step. `ESKFOrientationFilter`, which runs both `eskf` designs, propagates a 6×6 covariance each step and can skip the accelerometer's readings under acceleration.

Every filter gives q, the orientation body to navigation frame: `q.rotate(v_body)` is the vector in the navigation frame, the parent frame of Rotations and frames. The navigation frame is NED by default, x north, y east, and z down, for a body whose axes are forward, right, and down. `design::ReferenceFrame{NavFrame::ENU}` picks ENU, x east, y north, and z up, for a body forward, left, and up; `ESKFOrientationFilter` takes gravity and the field in its frame at each step, and `INSNavigator` its frame at construction.

The accelerometer reads the specific force, which points up at rest: (0, 0, −g) at rest and level in NED, (0, 0, +g) in ENU. Turn an IMU mounted otherwise to one of these before the step. The gyroscope reads rad/s, and `q.to_euler()` gives the ZYX yaw, pitch, and roll, of which the yaw in NED is the heading.

Navigation frames, alignment, and geodetic coordinates holds what the filters share. `align_orientation(accel, mag)` is the orientation of one reading at rest, to start a filter from with `set_orientation` in place of the identity, which it would take seconds to turn from. `heading(q)` is the heading of a body axis from north toward east, in either frame, and `ned_from_geodetic` places a GNSS fix in meters about an origin, for `INSNavigator::update_position`.

Madgwick and Mahony compare the magnetometer with a reference of its own dip, so the field's dip and magnitude do not matter to them; `eskf_marg` compares the whole vector with the `m_nav` you give it, so give it the local field.

Strapdown mechanization is the integration under `INSNavigator`, without aiding: dead reckoning, or an IMU simulated for a test. examples/estimation/eskf/ and examples/estimation/ins_navigator/ run an orientation filter and a navigator from the design to a SIL.

## Example

```cpp
// A 9-axis IMU (a gyroscope, an accelerometer, and a magnetometer) with its axes forward, right, and
// down, so the filter runs in NED, the default: q is body to (north, east, down). An IMU with its axes
// forward, left, and up takes design::ReferenceFrame{NavFrame::ENU} among the options instead.

// A Mahony filter: below Kp = 1 rad/s the accelerometer sets the tilt, above it the gyroscope does,
// and Ki = Kp²/4 learns the gyroscope's bias, critically damped. Each step takes its own dt.
constexpr auto kRes = design::mahony({.Kp = 1.0, .Ki = 0.25});

// On the target, in float: the gains are constants of the type, and a failed design does not compile
constinit Law<kRes, float> attitude;

// At start-up, at rest: the orientation of one reading, so the filter starts at the right heading
// instead of turning there from the identity. Nothing comes back for a reading of 0 or at a magnetic pole.
bool start(const Vec3<float>& accel, const Vec3<float>& mag) {
    const auto q0 = align_orientation(accel, mag); // in NED, as the filter
    return q0 && attitude.set_orientation(*q0);
}

struct Attitude {
    float roll{};    // [rad]
    float pitch{};   // [rad]
    float heading{}; // [rad], from magnetic north toward east: add the declination for true north
};

// Each IMU sample: accel [m/s²], gyro [rad/s], mag [µT], and dt [s] since the last one
Attitude attitude_tick(const Vec3<float>& accel, const Vec3<float>& gyro, const Vec3<float>& mag, float dt) {
    const Quaternion<float>& q = attitude.step(accel, gyro, mag, dt);
    const auto               e = q.to_euler(); // ZYX: yaw, pitch, and roll
    return {e.roll(), e.pitch(), heading(q)};  // in NED, the heading of the body's x is the ZYX yaw
}
```

## Designs

| Design | What it does |
| --- | --- |
| `complementary` | Designs a complementary filter, which fuses a rate with a reading of the same quantity. |
| `mahony` | Designs a Mahony filter, which estimates an orientation and corrects the gyroscope's bias from a gyroscope, an accelerometer, and a magnetometer, or from the first two alone. |
| `madgwick` | Designs a Madgwick filter, which estimates an orientation from a gyroscope, an accelerometer, and a magnetometer, or from the first two alone. |
| `eskf_imu` | Designs an attitude filter for an IMU without a magnetometer, which estimates an orientation and the gyroscope's bias with their covariance. |
| `eskf_marg` | Designs an attitude filter for an IMU with a magnetometer, which estimates an orientation and the gyroscope's bias with their covariance. |
| `ins_eskf` | Designs the filter of a strapdown inertial navigator, which estimates position, velocity, orientation, and the IMU's biases. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `ComplementaryFilter` | Fuses a rate that drifts with an absolute reading that is noisy, to estimate an orientation or one scalar. |
| `MahonyFilter` | Runs a Mahony filter, which estimates an orientation and corrects the gyroscope's bias from a gyroscope, an accelerometer, and a magnetometer, or the first two alone. |
| `MadgwickFilter` | Runs a Madgwick filter, which estimates an orientation from a gyroscope, an accelerometer, and a magnetometer, or the first two alone, by gradient descent. |
| `ESKFOrientationFilter` | Runs an error-state Kalman filter that estimates an orientation and the gyroscope's bias from an IMU, with or without a magnetometer. |
| `INSNavigator` | Runs a strapdown inertial navigator, which estimates position, velocity, orientation, and the IMU's biases from an IMU and aiding readings. |
| `DelayedINSNavigator` | Runs an `INSNavigator` whose aiding readings may arrive late, such as a GNSS fix, each applied at the time it was taken. |

## Blocks

| Block | What it does |
| --- | --- |
| Navigation frames, alignment, and geodetic coordinates | Names the navigation frames, NED and ENU, and gives gravity, a heading, an initial orientation, and local coordinates of a GNSS position in them. |
| Strapdown mechanization | Integrates IMU samples into an orientation, a velocity, and a position (strapdown mechanization), in NED or ENU. |

## Options

| Option | What it does |
| --- | --- |
| `OrientationEstimate` | Makes a complementary filter estimate an orientation from an accelerometer and a gyroscope. |
| `ScalarEstimate` | Makes a complementary filter blend one measurement with its rate, in place of an orientation from an accelerometer and a gyroscope. |
| `ReferenceFrame` | Sets the navigation frame an orientation filter estimates in: NED, the default, or ENU. |

## Specs

| Spec | What it does |
| --- | --- |
| `ComplementarySpec` | Sets a complementary filter's crossover by its time constant τ, where the rate hands over to the reading. |
| `MadgwickSpec` | Sets a Madgwick filter's gain from its gyroscope's measurement error. |
| `MadgwickGains` | Gives the gain β of a Madgwick filter directly. |
| `MahonyGains` | Sets the proportional and integral gains of a Mahony filter, which act on the orientation error. |
| `AttitudeNoise` | Gives an attitude filter the noise of its gyroscope, accelerometer, and magnetometer, and its initial uncertainty. |
| `INSNoise` | Gives an inertial navigator the noise of its IMU and of a position reading, and its initial uncertainty. |

Its designs take others too, which several topics share: they are under options and specs.
