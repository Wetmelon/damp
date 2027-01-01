An estimator turns the readings you have into the states a law needs: a speed from an encoder, a load that no sensor reads, an attitude from an IMU. Each is designed once, from a model and its noise, a bandwidth, or a gain, and ticks on the target.

| What you want to estimate | Topic |
| --- | --- |
| The states of a plant you have a model of, a load on it, or a speed from a position | [Kalman filters and observers](topic.kalman-filters-and-observers.html), whose table says which estimator to use |
| An orientation from an IMU, or a position and a velocity from an IMU and GNSS fixes | [Attitude and navigation](topic.attitude-and-navigation.html), whose table says which filter to use |
| A plant's parameters, such as an inertia, while its loop runs | [System identification](topic.system-identification.html) |

A law with an estimator inside, such as an LQG, needs no separate design: give [`design::state_feedback`](design.state_feedback.html) or [`design::mpc`](design.mpc.html) the noise, the poles, or the gain as an option.
