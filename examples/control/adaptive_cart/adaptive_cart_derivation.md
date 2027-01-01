# Cart that picks up a payload

The path for a plant whose parameters change while it runs and are not measured. A cart of 2 kg moves back and forth, and its mass triples on the way. The model is written once, as a function of the mass and the friction. `design::parameter_estimator` finds the two from the force and the position, and `design::adaptive` designs the LQGI again on what it finds. An `AdaptationGate` between them decides when.

Numbers match [`adaptive_cart_controller.hpp`](adaptive_cart_controller.hpp). They are plausible for a small belt-driven axis, not one maker's. The sketch and the SIL tick the same `AdaptiveCart<float>`.

## The model, once

The parameters are $`p = [m,\;b]`$, the mass and the friction. The force $`u`$ goes in, and an encoder reads the position:

```math
\dot x = \begin{bmatrix} 0 & 1 \\ 0 & -b/m \end{bmatrix} x + \begin{bmatrix} 0 \\ 1/m \end{bmatrix} u,\qquad y = \begin{bmatrix} 1 & 0 \end{bmatrix} x
```

`cart(p)` returns it in the scalar of `p`, so the design at compile time runs in `double` and the firmware in `float`.

| Symbol | Value | |
| --- | --- | --- |
| $`m`$ | 2 kg, then 6 kg | the cart, then with its payload |
| $`b`$ | 5 N·s/m | the friction |
| $`T_s`$ | 2 ms | the period |
| | 60 N | the drive's limit |
| | 20 µm | the encoder's noise per reading, 1σ |

## The law

```cpp
design::adaptive(kEmpty, [](const auto& p) {
    using T = damp::remove_cvref_t<decltype(p)>::value_type;
    return design::state_feedback(cart(p), static_cast<T>(kTs), kWeights, kNoise, kIntegral, kForce);
});
```

The LQGI starts on the empty cart, with a phase margin of 56°. Its margins say what the payload does to it:

| The design | On | Phase margin | Gain margin |
| --- | --- | --- | --- |
| for 2 kg | 2 kg | 56° | 24 dB |
| for 2 kg | 6 kg | 20° | 34 dB |
| for 6 kg | 6 kg | 57° | 27 dB |

The design for the empty cart does not lose the loaded one. It rings.

## The estimator

```cpp
design::parameter_estimator(cart, kEmpty, kTs,
                            design::KalmanNoise{.Q = diag(0.0, 1e-3), .R = kEncoderStd * kEncoderStd},
                            design::InputDisturbance{.walk = 5.0},
                            design::ParameterWalk{.walk = {0.02, 0.05}},
                            design::ParameterLimits{.lower = {1.0, 0.0}, .upper = {12.0, 50.0}})
```

- **Model.** It is the law's own `cart`, so the two cannot disagree about what a parameter means.
- **Load.** `InputDisturbance` adds a force $`d`$ to $`u`$, which the estimator finds beside the parameters. Its walk lets $`d`$ move by $`\sqrt{5 \cdot 1} = 2.2`$ N in 1 s. The SIL's cart is on a slope that pushes with 3 N, and has 0.5 N of dry friction. Without $`d`$ the estimator explains the force that holds the cart on the slope with the mass. The empty cart of 2 kg then reads 3.8 kg, at a higher confidence than the right estimate has (0.61 against 0.54). The 6 kg cart reads 6.3 kg while it moves, and climbs to the upper limit of 12 kg at rest. The law has no such state, as its integrator takes the load up.
- **Noise.** `.Q` is a density on the speed: the force that the model misses from one reading to the next.
- **Walk.** $`\sqrt{0.02 \cdot 1} = 0.14`$ kg in 1 s for the mass, and $`\sqrt{0.05 \cdot 1} = 0.22`$ N·s/m for the friction. The payload is a far larger step. The cart accelerates often enough for the readings to carry it.
- **Limits.** The mass stays above 1 kg, so the model never divides by 0.

## When to design again

The `AdaptationGate` starts on the empty cart's parameters, which the law is designed on, and `AdaptiveCart::adapt()` calls it once a period:

```cpp
AdaptationGateSpec kWhen{.max_step = {8.0, 40.0}, .size = {2.0, 40.0}, .min_confidence = 0.4, .settled_count = 100, .worthwhile_share = 0.1};
```

1. **The motion supports the estimate.** `confidence()` is at least 0.4, which is a combined 1σ of about 12 % of the empty cart's parameters.
2. **It is possible.** A step of more than 8 kg is no payload.
3. **It has settled.** Both parameters have stayed within 5 % of themselves for 100 periods, 0.2 s. On the way from 2 kg to 6 kg the confidence is high already, and each value between is wrong.
4. **It is worth it.** The mass or the friction is 10 % off the one that the law is designed on.

`.size` says what the 5 % and the 10 % are of. The mass is 2 kg or more, so for it they are of its own value. The friction counts as 40 N·s/m, so it is worth a design once it is 4 N·s/m off. That is little beside the 114 N·s/m that the law itself puts on the speed. With a `.size` of 5 N·s/m, its nominal value, the law would also be designed again at 0.33 s, on a friction of 5.9 N·s/m, which changes no number below.

The SIL's cart rests from 12 s to 24 s, which shows why the first is there. At rest the force is only the encoder's noise, fed back through the law. The estimate drifts on it from 6 kg down to its lower limit, 1 kg. Its confidence has fallen to 0.33 after the first second, and the law stays as it was. A law designed for 1 kg would be worse on this cart than the one it started with.

The confidence takes the model as true. An estimate that a missing load has biased passes the first test, which is why the load has a state.

## Results

From `adaptive_cart_sil.cpp`, on moves of 0.1 m:

| | Adaptive | Left on the empty cart's design |
| --- | --- | --- |
| Overshoot, empty | 15.2 mm | 15.2 mm |
| Overshoot with 6 kg | 17.1 mm | 36.8 mm |
| Within 1 mm of the target | after 0.47 s | not in the 1 s of the move |
| ∫\|e\| over the move | 12.2 mm·s | 17.1 mm·s |
| Overshoot after the rest | 16.3 mm | 37.5 mm |

The estimate is 5.76 kg one second after the pickup. `adapt()` designs the law once, 0.56 s after it.

## What it costs

On a PC, in `float`, the law's tick takes about 20 ns, the estimator's 0.3 µs, and a `set_plant` 3.7 µs. So the estimator is some 15 of the law's ticks, and a design some 180. The ratios are what carries over to a microcontroller, roughly: measure yours. Where a design does not fit in what a period leaves, make it in a background task and install it between ticks:

```cpp
const auto next = kLoop.design_at(p); // in the background
// between two ticks
if (!law.set_gains(next)) { /* the last design runs on */ }
```
