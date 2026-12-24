# Hydraulic cylinder on a proportional valve

The path for an actuator that is not a plain gain. A proportional valve moves a cylinder. Its flow is zero until the spool has left its overlap, it then rises faster than the current, and the limit is on the coil's current. The LQGI is designed on the cylinder and asks for a flow. `design::actuator_map` puts the inverse of the valve after it, with the coil's limit in amperes, and the tick is `amps = law.step(y_ref, y)`.

Numbers match [`proportional_valve_controller.hpp`](proportional_valve_controller.hpp). They are plausible for a small horizontal axis and a size 6 valve, not one maker's. The sketch and the SIL tick the same `Law<kValve, float>`.

## Plant

The state is $`x = [y,\;v,\;p]`$: position in mm, speed in mm/s, and load pressure in bar. The input is the flow $`q`$ in L/min, and the position is measured. The load pressure pushes the mass, and the oil between the valve and the piston is a spring:

```math
\dot v = \frac{100\,A}{m}\,p - \frac{10^3\,b}{m}\,v,\qquad
\dot p = \frac{4\beta}{V}\left(c_q\,q - A\,v - c_q\,c_l\,p\right),\qquad
c_q = \frac{10^6}{60}\;\frac{\mathrm{mm^3/s}}{\mathrm{L/min}}
```

| Symbol | Value | |
| --- | --- | --- |
| $`m`$ | 200 kg | the mass moved |
| $`A`$ | 1350 mm² | the piston's area, the same on both sides |
| $`V`$, $`\beta`$ | 0.8 L, 10 000 bar | the oil, and its bulk modulus |
| $`b`$, $`c_l`$ | 2 N per mm/s, 0.01 L/min per bar | the seals' friction, and the leak past the piston |

The mass on the oil's spring rings at $`\sqrt{675 \cdot 67.5} = 213`$ rad/s with little damping. 1 L/min moves the cylinder at 12.3 mm/s. The spool's own lag is left out.

## The law, in L/min

```cpp
design::state_feedback(kCylinder, kTs,
                       design::BrysonWeights{.y_max = {1.0}, .u_max = {3.0}},
                       design::KalmanNoise{.Q = diag(0.0, 1e4, 1e3), .R = kSensorStd * kSensorStd},
                       design::IntegralAction{.integral_max = 0.1})
```

- **Cost.** 1 mm of error weighs as much as 3 L/min. The gain on the position is 3.7 L/min per mm.
- **Filter.** The law reads only the position, so a Kalman filter estimates the speed and the load pressure.
- **Integrator.** It takes up what the valve's table and edges are off by.
- **Limit.** None here. The hardware has no limit in L/min.

The law does not see the valve. Where the table's slope is off, the loop's gain is off by the same ratio, so the law needs that much gain margin. The SIL's valve has up to 1.2 times the table's slope, and the loop has 16 dB of gain margin and 64° of phase margin.

## The valve, in amperes

```cpp
design::actuator_map(kFlow,
                     design::ActuatorCurve{.command = {-1.0, -0.6, -0.3, 0.0, 0.3, 0.6, 1.0}, .output = {-30.0, -13.9, -5.4, 0.0, 5.4, 13.9, 30.0}},
                     design::DeadZone{.lower = -0.25, .upper = 0.25, .step_width = 0.02},
                     design::ActuatorLimits{.lower = -kCoilMax, .upper = kCoilMax})
```

- **Curve.** The flow at each current. The currents are counted from the edge of the overlap: the valve opens at 0.25 A, and is fully open at 1.25 A.
- **Dead zone.** The overlap, ±0.25 A. A horizontal axis at rest needs no flow, so the noise of the reading takes the command across 0. With a plain jump the current then goes from edge to edge, 70 A of travel per second. A step 0.02 A wide brings that to 14 A/s, and the 0.2 mm move below takes 0.20 s in place of 0.07 s.
- **Limit.** The driver's 1 A. The table gives 19.9 L/min there.

While the coil is at its limit, the law is told each tick the flow that the table gives there. Its integrator holds, and its filter predicts with that flow.

## SIL

[`proportional_valve_sil.cpp`](proportional_valve_sil.cpp) integrates the cylinder with RK4 at 10 kHz, with 5 µm (1σ) of noise on each reading. Its valve is a bit off the table: the overlap is 0.26 A, the flow is 5 % less, and the curve is smooth. The cylinder moves 0.2 mm from rest, then to 100 mm at 2 s. The counterexample is the same LQGI with one gain from flow to current, its current clamped at 1 A after it.

| | 0.2 mm move, to within 0.05 mm | At the limit, the integrator moves by | Overshoot at 100 mm |
| - | ---- | ---- | ---- |
| `actuator_map`, the coil's limit in it | 0.20 s | 0.000 L/min | 0.6 mm |
| One gain, clamped outside the law | 1.30 s | 655 L/min | 76 mm |

- **The small move.** It asks for 0.7 L/min. Behind one gain that is 0.04 A, inside the overlap, and the cylinder stands still until the integrator has crossed it.
- **The large move.** The coil is at its limit for 0.43 s. With the map, the integrator's share of the flow stays where it was when the coil came onto its limit. Clamped outside the law, it charges on the whole error.

It fails `make` when the small move takes 0.4 s with the map, or less than three times as long without it, when the current passes the limit or comes onto it twice, when the integrator moves by 0.01 L/min there, when the cylinder passes 100 mm by 1 mm, or when the counterexample stops showing its windup.

The two losses are separate, and each has a remedy by hand:

- With the limit converted to 19.9 L/min and given to the law, still behind one gain, the overshoot is 0.4 mm, and the small move still takes 1.30 s. The number has to be converted again whenever the table or the coil's limit changes.
- With the table and the overlap inverted by hand after the law, and the clamp not reported, the small move takes 0.20 s, and the overshoot is 76 mm.
- With `back_calculate` added to that, given the flow of the table at each tick's current, the integrator stops: inside the 0.02 A step the valve gives less than the law asked for, and the law takes that for a clamp. The 0.2 mm move ends at 0.04 mm. `actuator_map` reports a cut only where a limit made one.

## Tick

The same object on the board and in the SIL:

```cpp
static constinit Law<kValve, float> law;
write_current(law.step(y_ref, read_position()));
```
