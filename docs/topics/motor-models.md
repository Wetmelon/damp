Each model is a function ẋ = f(x, u) with the motor's datasheet as its fields. `rest_point(speed)` says where it holds a speed against its load, [`design::linearize`](design.linearize.html) gives the linear plant there, and every design takes it: [`design::state_feedback`](design.state_feedback.html), [`design::mpc`](design.mpc.html), or [`design::pid`](design.pid.html) for one input and one reading. The law reads and commands absolute values.

| Motor | Model | States | Inputs |
| --- | --- | --- | --- |
| Synchronous, three-phase: surface or interior magnets, brushless DC, and synchronous reluctance | [`motor::PMSMModel`](block.synchronous-motors.html) | i_d, i_q, speed | v_d, v_q |
| Induction, squirrel cage, in the frame of its rotor flux | [`motor::InductionMotorModel`](block.induction-motors.html) | i_d, i_q, rotor flux, speed | v_d, v_q |
| Brushed, permanent magnets | [`motor::DCMotorModel`](block.dc-motors.html) | i, speed | v |
| Brushed, separately excited (SEPEX) | [`motor::SEPEXModel`](block.dc-motors.html) | i_a, i_f, speed | v_a, v_f |
| Stepper, microstepped | [`motor::StepperModel`](block.steppers.html) | i_a, i_b, position, speed | v_a, v_b |
| Stepper under field-oriented control | `motor::PMSMModel` with `.pole_pairs = 50` and `.phases = 2` | i_d, i_q, speed | v_d, v_q |

Most drives are not one law on all of these states, but a current loop with a speed or a position loop around it. The current loop's plant is a resistance and an inductance, [`motor::current_loop_pi`](block.field-oriented-control.html)'s. The outer loop's plant is what the shaft turns, from the torque to the angle: [`motor::RigidLoad`](block.mechanical-loads.html), or `motor::TwoMassLoad` where a shaft or a belt gives. They are plants for a [`design::kalman`](design.kalman.html) as well, which estimates the speed and the load torque from an encoder ([Motor estimators](topic.motor-estimators.html)).

Without a datasheet, or to check one, let the drive measure its own motor: [`motor::WindingTest`](block.motor-commissioning.html) finds the resistance and the inductances at standstill, `motor::EncoderTest` the encoder's direction, the pole pairs, and the offset, and `motor::FluxTest` the magnets' flux. Together they fill a `motor::PMSMModel`.

The models leave out the iron's losses and its saturation. Saturation matters most on an interior-magnet motor, whose L_q can fall by half at the rated current: give the inductances at the current you run at.
