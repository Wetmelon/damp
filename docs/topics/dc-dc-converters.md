A switching converter is a nonlinear plant: the duty multiplies a voltage or a current. Damp has the averaged model of seven converters. `rest_point(v_out)` says where a model rests at an output voltage, [`design::linearize`](design.linearize.html) gives the linear plant there, and every design takes it: [`design::state_feedback`](design.state_feedback.html), [`design::mpc`](design.mpc.html), or [`design::pid`](design.pid.html) for one duty and one reading. The law reads and commands absolute values, so its command is the duty itself.

| Converter | Output at rest | Model | Duty map | From the duty to the output voltage |
| --- | --- | --- | --- | --- |
| Buck | V_in·d | [`power::BuckModel`](block.buck-converter.html) | `power::BuckMap` | No zero |
| Boost | V_in/(1 − d) | [`power::BoostModel`](block.boost-converter.html) | `power::BoostMap` | A right-half-plane zero at (1 − d)²·R/L |
| Buck-boost, inverting | V_in·d/(1 − d) | [`power::BuckBoostModel`](block.inverting-buck-boost-converter.html) | `power::BuckBoostMap` | A right-half-plane zero at (1 − d)²·R/(d·L) |
| Four-switch buck-boost | V_in·d₁/d₃ | [`power::FourSwitchBuckBoostModel`](block.four-switch-buck-boost-converter.html) | `power::FourSwitchBuckBoostMap` | In boost operation, the boost's zero |
| Ćuk, inverting | V_in·d/(1 − d) | [`power::CukModel`](block.cuk-converter.html) | `power::BuckBoostMap` | Two right-half-plane zeros |
| SEPIC | V_in·d/(1 − d) | [`power::SEPICModel`](block.sepic-converter.html) | `power::BuckBoostMap` | A right-half-plane zero and a pair of zeros |
| Zeta | V_in·d/(1 − d) | [`power::ZetaModel`](block.zeta-converter.html) | `power::BuckBoostMap` | Two right-half-plane zeros |

There are two ways to close a loop on one:

| Loop | What it does |
| --- | --- |
| On the linearized model, with every state fed back or estimated | It sees the resonances and the right-half-plane zeros. It is designed about one operating point, and [`design::schedule`](design.schedule.html) covers several |
| A current loop behind a duty map, and a voltage loop around it | The map turns the average voltage across the inductor into the duty, from the input and the output voltage it reads each tick. The current loop's plant is then the inductor alone, 1/(L·s), at every voltage, and the voltage loop's `ActuatorLimits` are the current's limits |

The example shows both. The plant of the voltage loop is the closed current loop, [`design::close_loop`](design.close_loop.html) on the converter's model with the map in front of it, which has the right-half-plane zero and the load in it. [`design::cascade`](design.cascade.html) runs the two as one law. On a boost the voltage loop's gain follows V_in/vₒ and the zero follows its square, so check the margins at the highest and at the lowest input. A Ćuk, a SEPIC, and a Zeta have two inductors: run the current loop on L₁'s.

The models average over a PWM period, without the switching ripple and the losses, so give a law on the voltage an `IntegralAction`. They hold in continuous conduction: with a diode, a light load ends that, and with a synchronous rectifier they hold for a current of either sign. Most timers load a duty at the start of the next period. Give that wait to the designs as a [`design::InputDelay`](option.InputDelay.html)`{kTs}`, to `design::close_loop` too: at a crossover of a tenth of the switching frequency it takes 36° of phase.
