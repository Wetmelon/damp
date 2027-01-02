Damp designs the controller of a converter as it does any other, on a model of the plant. The power pack adds what is particular to power electronics on both sides of it. [DC-DC converters](topic.dc-dc-converters.html) has the models of the usual ones, to design on, and the maps that turn an inductor voltage into a duty. [Modulation and PWM](topic.modulation-and-pwm.html) turns the voltage a current loop asks for into the duties and the timer compares of an inverter. [Bridges and three-level legs](topic.bridges-and-three-level-legs.html) does it for the other topologies: a half bridge, a totem-pole corrector, and the legs of a three-level converter. [Losses and temperature](topic.losses-and-temperature.html) estimates how hot the switches run, and derates the current before they are too hot.

The loops themselves are core designs, under [Control](group.control.html) and [PLLs and tones](topic.plls-and-tones.html). Around a converter they are usually these:

| Converter | Current loop | Around it |
| --- | --- | --- |
| DC-DC | [`design::pid`](design.pid.html) on the inductor, 1/(L·s), behind a duty map | A voltage loop, as one law with it: [`design::cascade`](design.cascade.html) on [`design::close_loop`](design.close_loop.html) |
| Power-factor corrector | The same, with the line's shape as its reference: i_ref = P·v_ac/V_rms² | The bus voltage's loop, which commands the power P. Its plant is 1/(C·V_dc·s), and it reads the bus through a notch at twice the line's frequency |
| Three-phase, on a grid | A `design::pid` for each axis of the grid's frame, on 1/(L·s + R), with the grid's voltage added to its command. [`design::pll`](design.pll.html) gives the frame | The same bus loop, or the power you want |

Whatever the converter, the tick has three steps:

1. The law's `step` gives the voltage to apply.
2. The map's `modulate` gives the duties for it, from the voltages it reads in the same tick.
3. The law's `back_calculate` takes the map's `.v_sat`, the voltage those duties do apply. Without this step the integrals wind up whenever the duty or the bus is at a limit. A buck from 24 V to 12 V whose input had dropped to 10 V for 4 ms then put out 33 V when it came back, in place of 12.4 V.

The duties wait for the timer, which loads them at the start of the next period. Design each current loop with that wait, `design::InputDelay{kTs}`. The textbook gains of a current loop at a twentieth of the switching frequency, Kp = 2ωL and Kᵢ = ω²L, have 59° of phase margin without it and 18° with it.

Three examples have a whole converter each, from the designs to the tick in the PWM interrupt, and run it on a circuit that is simulated switch by switch: a [boost converter](https://github.com/Wetmelon/damp/tree/main/examples/power/boost), a [totem-pole power-factor corrector](https://github.com/Wetmelon/damp/tree/main/examples/power/totem_pole_pfc), and a [three-level grid inverter](https://github.com/Wetmelon/damp/tree/main/examples/power/grid_inverter). For a circuit of your own, [`sim::simulate_pwm_period`](block.simulation.html) steps it through a PWM period.

The pack is `damp/power_pack.hpp`, which `control.hpp` leaves out: include it, or the one header you use. Its types are in `damp::power` and `damp::thermal`.
