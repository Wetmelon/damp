# Position LQI with a force limit

The shortest path that still shows design-is-deploy: a mass-spring-damper, `design::state_feedback` on the continuous plant with an `IntegralAction` and an `ActuatorLimits`, and an actuator that cannot do what a step asks. The law clamps its own force and holds its integrator while the clamp is against it, so the tick is `law.step(y_ref, x)`.

Numbers match [`lqi_controller.hpp`](lqi_controller.hpp) ($`m`$, $`k`$, $`c`$, $`u_{max}`$). The sketch and the SIL tick the same `Law<lqi, float>`.

## Plant

Mass, spring, damper. The state is what you measure: $`x = [\mathrm{position},\;\mathrm{speed}]`$, $`u`$ is force, $`y`$ is position.

```math
\dot x =
\begin{bmatrix} 0 & 1 \\ -k/m & -c/m \end{bmatrix} x
+ \begin{bmatrix} 0 \\ 1/m \end{bmatrix} u,\qquad
y = \begin{bmatrix} 1 & 0 \end{bmatrix} x
```

Numbers in [`lqi_controller.hpp`](lqi_controller.hpp): $`m = 1\,\mathrm{kg}`$, $`k = 1\,\mathrm{N/m}`$, $`c = 0.5\,\mathrm{N\cdot s/m}`$. Same input-output map as $`G(s) = 1/(m s^2 + c s + k)`$. The actuator is $`|u| \le u_{max} = 1.2\,\mathrm{N}`$; the steady force at $`y_{\mathrm{ref}} = 1\,\mathrm{m}`$ is $`k y_{\mathrm{ref}} = 1\,\mathrm{N}`$.

## Design

```cpp
design::state_feedback(plant, Ts, design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1},
                       design::IntegralAction{.Q = 80.0}, design::SetpointWeights{.b = 0.0},
                       design::ActuatorLimits{.lower = {-u_max}, .upper = {u_max}})
```

The continuous plant and `Ts = 0.01` (100 Hz): the design discretizes the dynamics (ZOH) and the cost (Van Loan), adds an integrator on the position error with weight 80, and solves the DARE at compile time. $`R = 0.1`$ makes the law fast enough to need the clamp: unclamped, it asks 2.8 N per metre of step, so a 1 m step holds the force at 1.2 N for most of the rise. On a step small enough not to saturate it overshoots about 1 % and settles within 2 % in 1.6 s.

## Why the limit belongs in the design

With `ActuatorLimits` the law clamps its command, and its integrator sees the clamp: while the force is against the limit it takes only the part of each step that keeps the command there, and holds when the command is past the limit by more (conditional integration). The force rests on 1.2 N, flat, for the whole rise, and the law leaves the clamp near the target with nothing to unwind and finishes as the unsaturated design does.

Clamped outside the law, the integrator never hears of the clamp. It charges on the force the law asked for, about $`\int (y_{\mathrm{ref}} - y)\,dt`$ over the whole rise, and only an error of the other sign past $`y_{\mathrm{ref}}`$ discharges it: windup. A clamp that has to sit after the law (a driver's own limit) is reported with `law.back_calculate(u_sat)` before the next tick, to the same effect.

An `IntegralAction` alone also feeds $`y_{\mathrm{ref}}`$ forward through the model's steady state, which answers a step faster. Here that step asks for more force than the actuator has: the feedforward keeps the command on the limit longer, and the step overshoots by 6.5 %. `SetpointWeights{.b = 0.0}` leaves the reference to the integrator, as MATLAB®'s `lqi` does.

LQR with `TrackedOutputs` would hold $`y_{\mathrm{ref}}`$ only if the model and the plant match and nothing loads the input. LQI is the path when they will not.

## SIL

[`lqi_sil.cpp`](lqi_sil.cpp) integrates the plant with RK4 at 1 kHz under `sim::simulate_sampled`, the force held over each 10 ms period, from rest to $`y_{\mathrm{ref}} = 1\,\mathrm{m}`$. It runs the sketch's law and the same LQI designed without `ActuatorLimits`, its force clamped after it:

| | Overshoot | 2 % settling |
| - | --------- | ------------ |
| `ActuatorLimits` in the design | 0.5 % | 2.1 s |
| Clamped outside the law | 24 % | 5.0 s |

It fails `make` when the law's force leaves its limit or comes back onto it after leaving it or reverses while on it (a command that hunts across the limit), when the law overshoots 5 % or takes 3 s to settle (the full 1.2 N alone needs 1.6 s to cover the metre), when the clamped-outside one stops showing windup (15 % overshoot, 2 s later), or when either misses $`y_{\mathrm{ref}}`$ by 1 mm at 12 s.

## Tick

The same object on the board and in the SIL:

```cpp
static constinit Law<lqi, float> law;
write_force(law.step(y_ref, read_state()));
```
