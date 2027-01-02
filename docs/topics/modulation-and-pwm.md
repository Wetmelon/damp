Modulation is the last step of a current loop: it turns the voltage the loop asks for into the duties of the switches, and then into the compare levels of a timer. A [`power::ThreePhaseVSI`](block.inverter-modulation.html) does it for a three-phase inverter, in a motor drive or on a grid, and a `power::BipolarHBridges` for one or more H-bridges, such as a brushed DC motor's or a stepper's.

Each of them says what it can apply. `vmax(v_dc)` is the largest voltage it gives without distortion at that bus, which the current loop's limit and its anti-windup need, and `.clipped` in its output says that a command was past it.

| Scheme | When |
| --- | --- |
| `PWMScheme::SVPWM` | The usual choice, and the default: every leg switches each period, and the voltage reaches V_dc/√3 |
| `PWMScheme::THIPWM` | The same range by a third harmonic, where a smooth zero sequence matters |
| `PWMScheme::SPWM` | No zero sequence, for a neutral point that must not move: the voltage stops at V_dc/2 |
| `PWMScheme::DPWM1`, `DPWM0`, and `DPWM2` | Each leg rests for a third of the turn, which lowers the switching loss: around the voltage's peak, 30° before it, and 30° after it. Take the one whose rest covers the current's peak |
| `PWMScheme::DPWM3`, `DPWMMAX`, and `DPWMMIN` | The other discontinuous schemes: a lower harmonic distortion, or one rail alone |

Between the two switches of a leg the gate driver waits, its dead time, and the current then decides the voltage. Give the stage a [`power::DeadTime`](block.inverter-modulation.html) with the driver's wait, and it corrects each duty from the phase currents.

[`pwm_center_aligned_ccrs`](block.timer-compares.html) turns the duties into the compare levels of an up-down timer, rounded to its counts.
