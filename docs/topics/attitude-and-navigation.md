An attitude filter estimates an orientation from an IMU. The gyroscope's rates carry it from one sample to the next, and drift; the accelerometer, which reads gravity at rest, corrects roll and pitch; a magnetometer corrects the heading. Each filter is designed once, from a gain or from the sensors' noise, and its `step` takes the readings with the time since the last one, so no design holds a sample time.

Which to use depends on the IMU and the budget:

| What you have | What to use |
| --- | --- |
| A tilt to find, on the smallest budget | [`design::complementary`](design.complementary.html), which blends the gyroscope with the accelerometer at one crossover τ |
| One reading and its rate, such as a barometer's altitude and a climb rate | `design::complementary` with `ScalarEstimate` |
| A 6-axis IMU (a gyroscope and an accelerometer) or a 9-axis one (with a magnetometer), and a gyroscope whose bias drifts | [`design::mahony`](design.mahony.html), a proportional and an integral gain, whose integral learns the bias |
| The same IMU, and one gain to set | [`design::madgwick`](design.madgwick.html), one gain β and no bias |
| The sensors' noise, or a covariance to report | [`design::eskf_imu`](design.eskf_imu.html) (6-axis) or [`design::eskf_marg`](design.eskf_marg.html) (9-axis), an error-state Kalman filter of the orientation and the gyroscope's bias |
| A position and a velocity to find too | [`design::ins_eskf`](design.ins_eskf.html), a 15-state filter that integrates the IMU and corrects with GNSS positions, velocities, headings, or poses as they arrive |
| The same, with GNSS fixes that arrive 50 to 200 ms late | [`DelayedInsNavigator`](runtime.DelayedInsNavigator.html), which applies each one at the time it was taken |

Mahony and Madgwick cost a few vector operations a step. `ESKFOrientationFilter`, which runs both `eskf` designs, propagates a 6×6 covariance each step and can skip the accelerometer's readings under acceleration.

Every filter gives q, the orientation body to navigation frame: `q.rotate(v_body)` is the vector in the navigation frame, the parent frame of [Rotations and frames](block.rotations-and-frames.html). The navigation frame is NED by default, x north, y east, and z down, for a body whose axes are forward, right, and down. `design::ReferenceFrame{NavFrame::ENU}` picks ENU, x east, y north, and z up, for a body forward, left, and up; `ESKFOrientationFilter` takes gravity and the field in its frame at each step, and `InsNavigator` its frame at construction.

The accelerometer reads the specific force, which points up at rest: (0, 0, −g) at rest and level in NED, (0, 0, +g) in ENU. Turn an IMU mounted otherwise to one of these before the step. The gyroscope reads rad/s, and `q.to_euler()` gives the ZYX yaw, pitch, and roll, of which the yaw in NED is the heading.

[Navigation frames, alignment, and geodetic coordinates](block.navigation-frames-alignment-and-geodetic-coordinates.html) holds what the filters share. `align_orientation(accel, mag)` is the orientation of one reading at rest, to start a filter from with `set_orientation` in place of the identity, which it would take seconds to turn from. `heading(q)` is the heading of a body axis from north toward east, in either frame, and `ned_from_geodetic` places a GNSS fix in meters about an origin, for `InsNavigator::update_position`.

Madgwick and Mahony compare the magnetometer with a reference of its own dip, so the field's dip and magnitude do not matter to them; `eskf_marg` compares the whole vector with the `m_nav` you give it, so give it the local field.

[Strapdown mechanization](block.strapdown-mechanization.html) is the integration under `InsNavigator`, without aiding: dead reckoning, or an IMU simulated for a test. [examples/estimation/eskf/](examples/estimation/eskf/) and [examples/estimation/ins_navigator/](examples/estimation/ins_navigator/) run an orientation filter and a navigator from the design to a SIL.
