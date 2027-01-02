# A pendulum swung up and balanced — model note

Teaching notes for [`swing_up_controller.hpp`](swing_up_controller.hpp) and [`swing_up_sil.cpp`](swing_up_sil.cpp): a cart on a track that swings the pendulum on it up, and balances it.

[`control/cart_pole`](../cart_pole/) balances the same kind of pendulum with a linear law, from near upright. A linear model says nothing of a pendulum that hangs. So the usual machine has a law for the swing, a law for the balance, and a rule that says when to change from one to the other. Here one nonlinear MPC does both, because it plans on the equations of motion themselves.

---

## Nameplate (as in the example)

| Quantity | Code | Value |
| -------- | ---- | ----- |
| Mass of the cart $`M`$, and of the bob $`m`$ | `CartPole` | 0.5 kg, and 0.2 kg |
| Length $`\ell`$ | `CartPole` | 0.3 m |
| Friction on the cart $`b`$, and at the pivot $`\beta`$ | `CartPole` | 0.3 N·s/m, and 0.03 1/s |
| Largest force | `kForce` | 10 N |
| Track, to each side of the middle | `kTrack` | 0.35 m |
| Encoders | `kCartCount`, `kPoleCount` | 0.1 mm, and 4096 counts a turn |
| Sample period $`T_s`$ | `kTs` | 25 ms |

---

## Model

$`x = [p,\ \dot p,\ \theta,\ \dot\theta]`$ with $`\theta`$ from upright, and $`u`$ the force on the cart. With $`s = \sin\theta`$ and $`c = \cos\theta`$:

```math
\ddot p = \frac{u - b\,\dot p + m s\,(\ell\,\dot\theta^2 - g c)}{M + m s^2}, \qquad
\ddot\theta = \frac{g s - \ddot p\, c}{\ell} - \beta\,\dot\theta .
```

The fast mode at upright is at $`\sqrt{g (M + m)/(M \ell)} = 6.8`$ rad/s, so a fall grows by 900 times in the second that the law looks ahead.

## The law

`design::nmpc<40>` plans 40 periods ahead, 1 s. Its cost is the one of an LQR about upright, with the cart at the middle:

```math
\int \big(5\,p^2 + 0.1\,\dot p^2 + 10\,\theta^2 + 0.1\,\dot\theta^2 + 0.05\,u^2\big)\,dt ,
```

and what comes after the plan costs what that LQR would pay. So near upright, and inside the limits, the law is the LQR, and its QP takes no iteration. Far from it, the plan finds the swing: first away, to bring the pendulum to a swing, and then back under it. Nothing in the code says so.

The limit on the force is hard. The one on the track is soft, as by default: where the cart cannot stay inside, such as after a blow, it passes it by as little as the force allows, and the law still has an answer.

## The filter

The encoders read the position and the angle. An `ExtendedKalmanFilter` on the same equations finds the speeds. It predicts with the force that the law gave last, so it needs no delay.

## Upright is at every whole turn

The pivot's encoder counts on through whole turns. The bob may go over the top, and then the nearest upright is a turn further on. `SwingUp::step` moves its reference there once the pendulum is more than three quarters of a turn away from the last one. With half a turn in place of three quarters, a pendulum that hangs still would change its mind with the noise of its reading.

---

## What the SIL shows

The simulated bob is 15 % heavier than the model's, and the friction is a third higher on the cart and two thirds higher at the pivot.

| | |
| --- | --- |
| From hanging to upright | 0.98 s |
| The cart from the middle, over the whole run | 0.37 m at most, 2 cm past the limit after the blow |
| A blow of 12 rad/s on the balanced pendulum | It falls over, and is up again 2.3 s later |
| QP iterations in a tick | 156 at most after the blow, about 20 in the first swing, and 0 while it balances |
| Memory of the filter and the law | 19 KB |

`swing_up_3d.html` plays the run, with the bob's way in the plan of each tick.

## What it needs

- **Force to spare.** With 6 N in place of 10 N the simulated machine never gets up, and with the model's own bob and friction it does. The plan takes all of the force, and what the model does not know then leaves the bob short of the top each time.
- **A horizon as long as the maneuver.** With 0.5 s it takes 1.6 s to get up, and with 0.35 s it never does, as no plan that short ends upright.
- **Time.** A tick integrates the equations and their Jacobians along 40 steps, and then solves the QP. On a PC in `float` that is 0.1 ms on average and 1 ms after the blow. It was not measured on a microcontroller.
