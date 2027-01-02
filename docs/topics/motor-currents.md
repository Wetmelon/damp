Many currents make one torque, and the speed decides which of them the inverter can drive. The back-EMF grows with the speed until it uses up the voltage, at the base speed. Above it the flux has to go down, which costs current and, in the end, torque. Each motor's `current_reference(torque, speed, limit)` finds the current for a torque in one call, for the tick or for a table made at compile time:

| Motor | Below the base speed | Above it |
| --- | --- | --- |
| [`motor::PMSMModel`](block.synchronous-motors.html) | The least current for the torque (MTPA) | The least negative i_d that the voltage allows: field weakening |
| [`motor::InductionMotorModel`](block.induction-motors.html) | The rated magnetizing current | The most flux that the voltage allows |
| [`motor::SEPEXModel`](block.dc-motors.html) | The rated field current | The most field that the voltage allows |

Where the limits leave none of the torque, they give the most there is, and say so in `.limited` and `.torque`, which an outer loop takes in its `back_calculate`. The limits are the inverter's voltage and current in a [`motor::DriveLimit`](block.drive-and-battery-limits.html), and `motor::bus_current_ceiling` is the current that a battery's own limits leave.

[`design::foc`](design.foc.html) then designs the two loops that hold the currents, a PI on each axis, from the same model and a bandwidth. `Law<kLoops, float>` runs them, and `power::ThreePhaseVSI` turns their voltage into duties. The [FOC example](https://github.com/Wetmelon/damp/tree/main/examples/motor/foc) runs that loop, and the [servo drive](https://github.com/Wetmelon/damp/tree/main/examples/motor/servo_drive) puts a planned move and a position law around it, on switched legs.

A motor with three Hall sensors and no encoder can do without all of it: [`motor::HallDecoder`](block.six-step-commutation.html) reads the rotor's sector, and `motor::six_step` says which two phases to drive. And where the magnets' pull on the teeth shows in the speed, [`motor::CoggingCalibration`](block.cogging-torque.html) measures it for a feedforward.
