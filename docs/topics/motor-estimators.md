Field-oriented control needs the rotor's angle, and a speed loop needs the speed and does better with the load torque. Which estimator gives them depends on what is on the shaft:

| On the shaft | Use | It gives |
| --- | --- | --- |
| No sensor | [`design::flux_observer`](design.flux_observer.html), from the motor's voltages and currents | The electrical angle and the speed, while the motor turns |
| An encoder | [`design::kalman`](design.kalman.html) on a [`motor::RigidLoad`](block.mechanical-loads.html), with a [`design::InputDisturbance`](option.InputDisturbance.html) | The position, the speed, and the load torque |
| An encoder, and a belt or a long shaft to the load | `design::kalman` on a `motor::TwoMassLoad`, with a [`design::CustomDisturbance`](option.CustomDisturbance.html) at the load's side | The same of both sides |
| An encoder, and no model of the load | [`design::encoder_tracker`](design.encoder_tracker.html) | The position and the speed |
| Three Hall sensors | [`motor::HallDecoder`](block.six-step-commutation.html) | The angle to 60°, and the speed |

The flux observer knows the angle only from the back-EMF. It needs another source to start, such as a field turned in open loop until the motor is fast enough, whose angle `reset(theta, speed, i)` takes over. Near standstill it is only as good as the voltage it is given, so compensate the inverter's dead time. [Its page](design.flux_observer.html) has the lowest speed, and what each error does to the angle.

A shaft that turns many times outgrows a `float`: at a million turns it has steps of 1/16 turn. `motor::take_position` moves the position out of the filter into a [`MultiTurn`](block.angles-in-turns.html) at each tick, which holds it to 2⁻³² of a turn.
