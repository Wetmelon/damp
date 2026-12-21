# Low-pass filter design — model note

Teaching notes for [`lpf_filter.hpp`](lpf_filter.hpp).

There is no plant ODE in this file — only filter models: continuous
prototypes discretized at compile time, deployed as float `LowPass` laws, and
a SIL that checks both at their corner and the first order's step.

---

## Nameplate (as in the example)

| Quantity | Code | Value |
| -------- | ---- | ----- |
| Cutoff $`f_c`$ | `fc` | 10 Hz |
| Sample time $`T_s`$ | `Ts` | 1 ms (1 kHz) |
| 2nd-order damping $`\zeta`$ | $`1/\sqrt{2}`$ | Butterworth |

Objects:

- `coeffs1 = design::lowpass<1>({.cutoff = fc}, Ts)`, deployed as `Law<coeffs1, float> lpf` (prewarped Tustin of the first-order section; the sketch's filter)
- `coeffs2 = design::lowpass<2>({.cutoff = fc}, Ts)`, deployed as `Law<coeffs2, float> lpf2` (second-order Butterworth, one section $`(b_0,b_1,b_2),(a_1,a_2)`$)

The designs run in double at compile time; the `Law` rounds each coefficient to float once, as a constant of its type.

---

## Continuous prototypes

First order — cutoff $`\omega_c = 2\pi f_c`$, time constant $`\tau = 1/\omega_c`$:

```math
H_1(s)
=
\frac{1}{\tau s + 1}
=
\frac{\omega_c}{s + \omega_c}
```

Second order (natural frequency $`\omega_c`$, damping $`\zeta`$):

```math
H_2(s)
=
\frac{\omega_c^2}{s^2 + 2\zeta\omega_c s + \omega_c^2}
```

With $`f_c = 10`$ Hz: $`\omega_c \approx 62.83`$ rad/s. $`\zeta \approx 0.707`$ gives a
maximally flat passband for the second-order low-pass.

---

## Discrete design (library path)

`design::lowpass<N>({.cutoff = fc}, Ts)` uses Tustin (bilinear) discretization
$`s \leftarrow (2/T_s)\,(1 - z^{-1})/(1 + z^{-1})`$ with the prototype prewarped, so the
−3 dB corner lands on $`f_c`$ exactly. It gives sections, a first-order one for an odd order
and a second-order one for each pole pair, each with a DC gain of 1.

First-order section:

```math
y[k]
=
b_0\, x[k] + b_1\, x[k-1] - a_1\, y[k-1]
```

with $`H(z=1) = 1`$ (DC pass-through). A second-order section adds $`b_2, a_2`$ taps.
`LowPass` runs each section around $`z = 1`$, on the sums $`b_0 + b_1 + b_2`$ and
$`1 + a_1 + a_2`$ in place of $`b_1`$ and $`a_1`$, with the rounding of its output fed
back, so a float filter far below the sample rate still settles to its DC gain.

Runtime: `lpf.step(x)` filters one sample. The SIL ([`lpf_sil.cpp`](lpf_sil.cpp)) runs
both float filters on a sine at $`f_c`$ and reads the amplitude off the last half
second: $`1/\sqrt{2}`$ (−3.01 dB) on both, to 0.1 %. Then a unit step through the
first order: it rises to 1 and never past it, and after 100 samples (6.3 time
constants, $`\tau = 1/(2\pi f_c) = 16`$ ms) is within 0.5 % of 1. It fails `make`
when either leaves its band.

---

## Files

| File | Role |
| ---- | ---- |
| [`lpf_derivation.md`](lpf_derivation.md) | This short filter model |
| [`lpf_filter.hpp`](lpf_filter.hpp) | Nameplate + the `design::lowpass<N>` designs |
| [`lpf_sketch.cpp`](lpf_sketch.cpp) | Flashable sketch: a sample in, the filtered sample out |
| [`lpf_sil.cpp`](lpf_sil.cpp) | The float filters at $`f_c`$ and on a step, checked (no plant ODE) |

No plot; console output only.
