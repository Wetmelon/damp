Every estimator here ticks the same way. `predict(u)` carries the estimate over one period with the input the plant receives over it, and `update(y)` corrects it with the reading taken at the period's end. `step(y, u)` is both in one call, with u the input applied over the last period.

For the lowest latency, split the tick: `update(y)`, then the law on the estimate, then `predict(u)` with the command it just gave, so a reading reaches the command in the tick that took it. Call `predict` every tick and `update` when a reading arrives: a sensor read every few ticks runs on the same filter, which follows its model in between.

Which to use depends on the plant and its readings:

| What you have | What to use |
| --- | --- |
| A linear plant, readings at a fixed rate, and their noise | [`design::kalman`](design.kalman.html), run as a [`FixedGainObserver`](runtime.FixedGainObserver.html): a constant gain |
| The same plant, with error poles to place or a gain you have | [`design::observer`](design.observer.html) with `ObserverPoles` or an `ObserverGain` |
| A reading whose noise or C changes, sensors at their own rates, or an uncertain start | The same Kalman design, run as a [`KalmanFilter`](runtime.KalmanFilter.html), which propagates the covariance each tick |
| A linear plant whose A changes at run time | `KalmanFilter`, with each period's transition: `predict(u, Phi)` |
| A nonlinear plant near one operating point | `design::kalman` on its [`design::linearize`](design.linearize.html) |
| A nonlinear plant far from any one point | [`ExtendedKalmanFilter`](runtime.ExtendedKalmanFilter.html), which linearizes at the estimate, or [`UnscentedKalmanFilter`](runtime.UnscentedKalmanFilter.html), which needs no Jacobian, on your model as a callable |
| The same filter, and a reading that arrives late, such as a camera's | [`LateReadings`](runtime.LateReadings.html), which applies it at the time it was taken |
| A state you integrate yourself, such as a quaternion, and its small error to estimate | [`ErrorStateKalmanFilter`](runtime.ErrorStateKalmanFilter.html). For an attitude or a position from an IMU, the filters of [Attitude and navigation](topic.attitude-and-navigation.html) already do it |
| An estimate that must stay inside limits, such as a level ≥ 0 | [`design::mhe`](design.mhe.html), which solves a window of readings as a small QP each tick |
| Counts from an encoder, and a speed to find | [`design::encoder_tracker`](design.encoder_tracker.html), the encoder PLL, which does not differentiate the counts |
| A noisy signal without a model, and its derivative to find | [`design::exact_differentiator`](design.exact_differentiator.html), from a bound L on the second derivative |

Where a filter starts is an option on every one of them, `InitialEstimate{x0}` and `InitialCovariance{.P0 = P0}`: of the design, or of the constructor of a filter built from its model, such as an `ExtendedKalmanFilter`. On `design::mhe` the covariance goes with a `RecursiveArrival`. `reset()` returns there.

A disturbance observer estimates what pushes the plant, so that the command can cancel it:

| What you have | What to use |
| --- | --- |
| A Kalman filter, or a law with one | A disturbance model among its options, such as `InputDisturbance`, which estimates the load as a state |
| The plant's order and its input gain b₀ alone | [`design::eso`](design.eso.html), an extended state observer |
| A nominal model of the plant | [`design::dob`](design.dob.html), Ohnishi's disturbance observer, which inverts the model through a Q filter (Pₙ⁻¹Q) |
| A prediction you form with your own model | [`design::innovation_dob`](design.innovation_dob.html), which integrates that prediction's error |

`design::exact_differentiator` is Levant's sliding-mode differentiator: exact without noise, and within about √(L·ε) of the derivative under noise bounded by ε. `design::kalman` takes, on a continuous plant, Q as a density and R as each reading's variance.
