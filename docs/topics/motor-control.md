Damp designs the controller of a motor as it does any other, on a model of the plant. The motor pack has the models and what is particular to motors around them. [Motor models](topic.motor-models.html) has the usual machines, and what they turn, as plants for [`design::linearize`](design.linearize.html) and every design after it. [Motor estimators](topic.motor-estimators.html) finds the angle and the speed without a sensor, and the load torque from an encoder. [Motor currents](topic.motor-currents.html) turns a torque into the currents that make it, at any speed and inside the drive's limits, and regulates them.

The pack is `damp/motor/`, which `control.hpp` leaves out: include the header you use. Its types are in `damp::motor`. The inverter between the two is in the power pack, under [Modulation and PWM](topic.modulation-and-pwm.html).

Every motor has one set of units and signs:

| Quantity | In |
| --- | --- |
| The shaft's speed, `speed` | Turns/s, so 60 RPM is 1 |
| The shaft's angle, `position` | Turns: a [`TurnPhase`](block.angles-in-turns.html) on one turn, and a `MultiTurn` over many |
| The rotor's electrical angle | A `TurnPhase`, `shaft.electrical(pole_pairs)` |
| An electrical frequency, such as the slip's | Hz |
| The parameters | SI, as datasheets give them: Ω, H, Wb, N·m/A, and kg·m², and per rad or rad/s where a comment says so |
| dq currents and voltages | The peak of the phase quantity, so power and torque of a three-phase motor have a factor 3/2 |
| Torque and power | Positive as a motor with a positive speed. Braking takes torque times speed below 0 |
