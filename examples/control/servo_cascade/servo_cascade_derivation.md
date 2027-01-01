# Motor position cascade

A drive's usual structure: a current loop in the PWM interrupt, and a slower position loop that commands it. The position loop is designed on what it really drives, the current loop closed on the motor, which `design::close_loop` gives as a discrete plant at the outer period. The outer law is then an ordinary state-feedback design on that plant: here an LQGI that reads the encoder and holds the angle under a load.

Numbers match [`servo_cascade_controller.hpp`](servo_cascade_controller.hpp). The sketch and the SIL tick the same `Law<drive, float>`.

## Plant

A DC motor. The state is $`x = [i,\;\omega,\;\theta]`$ (current, speed, angle), the input is the voltage $`v`$, and the readings are the current and the angle:

```math
\dot x =
\begin{bmatrix} -R/L & -K_t/L & 0 \\ K_t/J & -b/J & 0 \\ 0 & 1 & 0 \end{bmatrix} x
+ \begin{bmatrix} 1/L \\ 0 \\ 0 \end{bmatrix} v,\qquad
y = \begin{bmatrix} 1 & 0 & 0 \\ 0 & 0 & 1 \end{bmatrix} x
```

$`R = 0.5\,\Omega`$, $`L = 0.5\,\mathrm{mH}`$ (an electrical pole at 1000 rad/s), $`K_t = 0.05\,\mathrm{N\,m/A}`$, $`J = 10^{-4}\,\mathrm{kg\,m^2}`$. The bridge gives $`|v| \le 24\,\mathrm{V}`$, and the position loop may ask for $`|i| \le 5\,\mathrm{A}`$.

## Inner loop: current PI at 10 kHz

```cpp
design::pid(winding, kTsCurrent, design::PolePlacement{.omega_n = 3000.0}, design::ActuatorLimits{.lower = -v_max, .upper = v_max})
```

The PI is designed on the winding alone, $`L\,\dot i = -R\,i + v`$, its poles placed at 3000 rad/s. The back-EMF it leaves out is a slow disturbance to it. It is not left out of the cascade: `close_loop` closes the PI on the whole motor.

## The closed current loop

```cpp
design::close_loop(motor, current, design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{10})
```

The PI reads output 0, the current. The outer law reads output 1, the angle. The PI ticks 10 times per outer tick, and the outer command is held over those 10. The model samples the motor under a zero-order hold at 0.1 ms, closes the PI's discrete tick on it, and takes 10 of those steps per 1 ms. It is exact for the linear loop: the motor's three states and the PI's two, from $`i_{\mathrm{ref}}`$ to $`\theta`$. The angle is an integrator outside the current loop, a mode the PI does not read, so `close_loop` leaves it to the outer design.

## Outer loop: position LQGI at 1 kHz

```cpp
design::state_feedback(current_loop,
                       design::BrysonWeights{.y_max = {0.1}, .u_max = {i_max}},
                       design::KalmanNoise{.Q = diag(0.0, 1e-2, 0.0, 0.0, 0.0), .R = kEncoderStep * kEncoderStep / 12.0},
                       design::IntegralAction{.integral_max = 0.002}, design::SetpointWeights{.b = 0.0},
                       design::ActuatorLimits{.lower = -i_max, .upper = i_max})
```

The model is already discrete at 1 ms, so the call takes no `Ts`.

- **Cost.** Bryson's rule on the output and the input: 0.1 rad of angle error costs as much as $`i_{max}`$ of current.
- **Filter.** The law reads only the encoder, so a Kalman filter estimates the model's five states. The process noise is on the speed alone, the load torque's. The reading's variance is the encoder's quantization, $`q^2/12`$ for a 12-bit count $`q = 2\pi/4096`$.
- **Integrator.** It holds the angle under a constant load. With a `SetpointWeights` of `b = 0` the integrator alone takes the angle to $`y_{\mathrm{ref}}`$, as MATLAB®'s `lqi` does, so a step does not overshoot.
- **Limit.** The current reference is clamped to $`\pm i_{max}`$, and the integrator holds against the clamp.

## Both loops as one law

```cpp
design::cascade(position, current_loop)
```

The cascade takes the PI, its reference, and the 10 ticks from `current_loop`. The interrupt calls one `step(angle_ref, angle, current)` every 0.1 ms, which runs the LQGI on the first call and every 10th after it, ahead of the PI. While the PI holds the voltage at the supply, or at a clamp reported with `back_calculate`, the cascade tells the LQGI where the current is, so its integrator does not wind up. Two laws ticked by hand leave that out.

The rule of thumb for a cascade is an inner loop five to ten times faster than the outer one. The SIL's file asks for 10, and does not compile with less:

```cpp
constexpr auto separated = design::cascade(position, current_loop, design::Separation{.min_ratio = 10});
static_assert(separated);
```

The current loop's bandwidth is 3196 rad/s and the position loop's 101 rad/s, 31 times slower. The check is in the SIL and not in the sketch because it takes more constant evaluation than clang's default budget allows ([known limitations](../../../docs/known_limitations.md)).

### In two contexts

One law belongs in one interrupt. When the position loop takes too long for the 0.1 ms of the PWM interrupt, run the two laws apart, the current loop in the interrupt and the position loop in a slower task. The designs are there on their own, `drive.outer` and `drive.inner` (here `position` and `current`), each a `Law` of its own: `Law<position, float>` and `Law<current, float>`. What the cascade did is then yours: hand the current reference over in one write, and, while the voltage is on its limit, call `back_calculate` on the position law with the current that the inner loop reached. A reference that the interrupt reads one tick late is a delay that `close_loop` does not model.

## What the SIL shows

The motor is integrated with RK4 at 100 kHz, with the cascade's step every 0.1 ms, as in the sketch's interrupt.

| Run | Result |
| --- | --- |
| 0.1 rad step, nothing clamps | no overshoot, 2 % in about 90 ms |
| The same step on `close_loop`'s model, the same law | the angle agrees with the motor's to about 4e-8 rad, the RK4 step's error |
| 0.05 N·m load (1 A of torque) at 0.5 s | the angle sags about 0.025 rad, back to y_ref within 1e-4 rad by 1 s |
| 3 rad move | the current reference rests on 5 A, then the move ends without overshoot in about 0.1 s |

The SIL returns nonzero when a result leaves its band.

## Forking it

- Another motor: change the nameplate. Keep the current poles a few times above the electrical pole and well below the PWM rate.
- Another outer law: any design that takes a discrete plant takes `current_loop`, for example `design::mpc<NP, NC>(current_loop, …)` or `design::pid(current_loop, design::LoopShape{…})`.
- A speed loop: read the speed in place of the angle with `design::OuterOutputs{…}` on a plant whose `C` has it.

## Files

| File | Role |
| --- | --- |
| [`servo_cascade_controller.hpp`](servo_cascade_controller.hpp) | Nameplate, plant, the current PI, `close_loop`, the position LQGI, and their cascade |
| [`servo_cascade_sketch.cpp`](servo_cascade_sketch.cpp) | The PWM interrupt: one `step` of the cascade |
| [`servo_cascade_sil.cpp`](servo_cascade_sil.cpp) | Host SIL with the bands above |
