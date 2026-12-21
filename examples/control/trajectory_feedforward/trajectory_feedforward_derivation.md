# Linear axis on a planned move

A regulator follows a moving reference only once it has fallen behind it. A planned move tells the controller in advance what force the move needs, so the force can go out on time and the regulator is left only what the model gets wrong. Here `design::state_feedforward` turns the planned state into that force, and an LQR takes both as its planned trajectory: `law.step(x_ref, u_ref, x)`.

Numbers match [`trajectory_feedforward_controller.hpp`](trajectory_feedforward_controller.hpp). The sketch and the SIL tick the same `Law<feedforward, float>` and `Law<lqr, float>`.

## Plant

A carriage on a guide, driven by a force. The state is $`x = [p,\;v]`$ (position, speed), $`u`$ is the force:

```math
\dot x = \begin{bmatrix} 0 & 1 \\ 0 & -c/m \end{bmatrix} x + \begin{bmatrix} 0 \\ 1/m \end{bmatrix} u
```

$`m = 2\,\mathrm{kg}`$, $`c = 4\,\mathrm{N\,s/m}`$, and the drive gives $`|u| \le 60\,\mathrm{N}`$. The laws run at 1 kHz.

## The planned move

A cycloidal profile takes the carriage $`d = 0.2\,\mathrm{m}`$ in $`T = 0.25\,\mathrm{s}`$. With $`s = t/T`$ clamped to $`[0, 1]`$:

```math
p^\star = d\left(s - \frac{\sin 2\pi s}{2\pi}\right),\qquad v^\star = \frac{d}{T}\left(1 - \cos 2\pi s\right)
```

Its acceleration $`(2\pi d/T^2)\sin 2\pi s`$ starts and ends at 0, so the force has no step. Its peak, about $`20\,\mathrm{m/s^2}`$, asks for about 44 N. The firmware evaluates `planned(t)` from its tick count each period.

## Feedforward: the model's inverse

```cpp
design::state_feedforward(axis, Ts)
```

On the sampled model $`x_{k+1} = A x_k + B u_k`$, the input that moves it from the planned state now to the planned state one period ahead solves $`B u = x^\star_{k+1} - A x^\star_k`$. With one input and two states this is a least-squares solve, $`u^\star_k = B^{+}(x^\star_{k+1} - A x^\star_k)`$, which `StateFeedforward::control(x_ref, x_ref_next)` runs as two matrix-vector products. Where the plan is a trajectory of held forces, $`u^\star`$ is exact. The cycloid is close to one at 1 kHz.

## Feedback: the LQR about the plan

```cpp
design::state_feedback(axis, Ts, design::LQRCost{.Q = diag(1e5, 10.0), .R = 0.01},
                       design::ActuatorLimits{.lower = {-F_max}, .upper = {F_max}})
```

A regulator's `step(x_ref, u_ref, x)` runs $`u = u_{\mathrm{ref}} - K(x - x_{\mathrm{ref}})`$, clamped to the drive's force. With $`u_{\mathrm{ref}} = u^\star`$ the feedback sees only the error the feedforward left. With $`u_{\mathrm{ref}} = 0`$ it has to make the whole force from the error.

## What the SIL shows

The axis is integrated with RK4 at 10 kHz.

| Axis | Largest error, with the feedforward | Largest error, LQR alone |
| --- | --- | --- |
| The model's ($`m`$, $`c`$) | about 2 µm | about 13 mm |
| 20 % heavier, 50 % more friction | about 3 mm | about 16 mm |

On the model's axis, the error left is the gap between the cycloid and a trajectory of held forces. On the heavier axis, the feedforward is short by the mass and friction it missed, and the LQR makes up the rest. Both runs end at rest on the target. The SIL returns nonzero when a result leaves its band.

## Planning the output instead

When the plan gives only the output, a position with no speed, `design::output_inverse<NP>(axis, Ts, …)` gives both $`x^\star`$ and $`u^\star`$ from the output reference over a preview of `NP` samples, and the tick becomes `const auto p = inverse.step(preview); law.step(p.x, p.u, x);`. It also handles a plant whose zeros are outside the unit circle, which a plain inverse would make unstable.

## Files

| File | Role |
| --- | --- |
| [`trajectory_feedforward_controller.hpp`](trajectory_feedforward_controller.hpp) | Nameplate, plant, the planned move, the feedforward, and the LQR |
| [`trajectory_feedforward_sketch.cpp`](trajectory_feedforward_sketch.cpp) | The loop: plan, feedforward, LQR |
| [`trajectory_feedforward_sil.cpp`](trajectory_feedforward_sil.cpp) | Host SIL with the bands above |
