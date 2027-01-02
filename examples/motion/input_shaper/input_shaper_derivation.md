# Overhead crane with an input shaper

A load on a cable swings after the trolley stops. An input shaper filters the trolley's command so that the swings it starts cancel, with no sensor on the load. Numbers match [`input_shaper_controller.hpp`](input_shaper_controller.hpp).

## The load

With the trolley at $`p`$ and the cable at an angle $`\theta`$ from vertical:

```math
\ddot\theta = -\frac{g\sin\theta + \ddot p\cos\theta}{L} - 2\zeta\omega\dot\theta, \qquad \omega = \sqrt{g/L}
```

A cable of $`L = 5\,\mathrm{m}`$ gives $`f = \omega/2\pi = 0.223\,\mathrm{Hz}`$, a swing of 4.5 s, with a damping ratio $`\zeta = 0.01`$. The frequency depends on the length and not on the load's mass. The SIL integrates this model, and a trolley that follows its speed command with a 0.1 s lag.

If you do not know the cable's length or the damping, measure them: pull the load aside, let it go, and log its angle while the trolley stands still. `design::fit_ring_down(angle, Ts).mode` is then the mode that `design::input_shaper` takes. The SIL logs 30 s of a 3° swing through an encoder of 2,000 counts a turn. The fit finds the frequency within 0.2 %, and gives the same shaper.

## The command

`design::trajectory` plans the move, an S-curve, and the shaper filters its speed, which is what a crane's drive takes. The impulses add up to 1, so the shaped speed covers the same distance. A speed is 0 at rest, so the shaper starts empty. A drive that takes a position would shape the position instead, after a `reset(position)`.

A new target on any tick plans again from the state the move has. The shaper runs on through it.

## Why an EI

The hoist changes $`L`$, and so the frequency. `design::ZVD` leaves nothing at the design's frequency, and `design::EI` leaves its tolerance $`V`$ there and stays under it over a wider band. With $`V = 0.05`$ that band is about ±20 % of the frequency:

```math
\frac{L}{1.2^2} \le L' \le \frac{L}{0.8^2} \quad\Rightarrow\quad 3.5\,\mathrm{m} \le L' \le 7.8\,\mathrm{m}
```

The price is time: the command ends one swing later, 4.5 s here. The delay line is that long too, 225 samples at 20 ms, or 0.9 kB in float.

## What the SIL shows

An 8 m move, and the sway left once the trolley has stopped:

| Cable | Without the shaper | With it | Left |
| --- | --- | --- | --- |
| 2 m | 15 cm | 8.5 cm | 58 % |
| 3.5 m | 25 cm | 1.0 cm | 4 % |
| 5 m (the design's) | 57 cm | 2.8 cm | 5 % |
| 7.5 m | 124 cm | 4.3 cm | 3 % |
| 10 m | 116 cm | 18 cm | 15 % |

The SIL returns nonzero when a result leaves its band. Plot: `examples/plots/motion/input_shaper.html`.
