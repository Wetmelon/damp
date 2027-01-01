A converter's bridge turns the voltage a law asks for into switching. Each type here holds the settings of one topology and has one call, `modulate`, which gives the duties for a timer. A half bridge, a totem pole, and three-level legs also say in `.v_sat` what voltage those duties apply. Give it to the law's `back_calculate` on every tick, and the law's integral stops where the bus does. A `BipolarHBridges` and a `ThreePhaseVSI` say beforehand what the law may ask for, with `vmax(v_dc)`.

| Topology | Use | Its voltage |
| --- | --- | --- |
| Half bridge, against the middle of the bus | [`power::HalfBridgeMap`](block.half-bridge.html) | ±V_dc/2 |
| Full bridge (H-bridge) | [`power::BipolarHBridges`](block.inverter-modulation.html)`<1>` | ±V_dc |
| Three-phase, two levels | [`power::ThreePhaseVSI`](block.inverter-modulation.html) | V_dc/√3, peak of a phase |
| Three-level legs: NPC, T-type, or ANPC | [`power::ThreeLevelLegs`](block.three-level-legs.html)`<N>` | ±V_dc/2 each. Two legs make a full bridge, and three reach V_dc/√3 |
| Totem-pole power-factor corrector | [`power::TotemPoleMap`](block.totem-pole-corrector.html) | Of the inductor, from the line |
| Power-factor corrector behind a diode bridge | [`power::BoostMap`](block.boost-converter.html) | Of the inductor, from the rectified line |

An NPC, a T-type, and an ANPC leg take the same two duties, so one type runs all three, and its page says which switch takes which. A leg of four or six switches needs two timer channels, each with its complement and its dead time.

A three-level converter splits its bus with two capacitors, and its currents pull the midpoint between them away from the middle. `ThreeLevelLegs` holds it there with a [`power::NeutralPointBalance`](block.three-level-legs.html) and a reading of its voltage. It adds the same offset to every leg, which the load does not see, and takes the offset back where a command needs the whole bus.
