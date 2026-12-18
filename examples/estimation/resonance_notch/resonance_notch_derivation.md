# A notch from a measured resonance — the measurement and the notch

Teaching notes for [`resonance_notch_filter.hpp`](resonance_notch_filter.hpp) / [`resonance_notch_sil.cpp`](resonance_notch_sil.cpp).

A structural resonance measured on the target with a stepped sine and the frequency-response estimator designed from the same table, found in the table with `design::extract_modes`, and taken out of every command with a notch designed on it at run time.

---

## Nameplate

| Symbol | Code | Value | Meaning |
| ------ | ---- | ----- | ------- |
| $`T_s`$ | `kTs` | $`0.25`$ ms | Loop period (4 kHz) |
| $`A`$ | `kTorque` | $`0.1`$ N·m | The sweep's amplitude |
| $`f_i`$ | `kTable.frequencies_hz` | $`90`$ to $`150`$ Hz, $`1`$ Hz apart | The band searched for the resonance, finer than its width |

`kTable` is a `design::SteppedSineSpec<61, double>`, filled by a `constexpr` loop. Both `kSweep = design::stepped_sine(kTable, kTs)` and `kResponse = design::frequency_response_estimator(kTable, kTs)` read it, so the estimator's points are the generator's frequencies and it moves to the next one on the sample the generator does.

---

## The measurement

At each frequency the sweep runs `settle_cycles = 30` periods, which the estimator discards while the mode's transient dies out (its time constant $`1/(\zeta\omega_n)`$ is 5 periods), then `cycles_per_freq = 20` periods in `blocks = 2` blocks. Over each block the estimator sums the torque $`u`$ and the speed $`y`$ against $`e^{-j\omega n}`$, and over the blocks

```math
G = \frac{\sum Y \bar U}{\sum |U|^2}, \qquad \gamma^2 = \frac{|\sum Y \bar U|^2}{\sum |U|^2 \sum |Y|^2}
```

the H1 estimate and its coherence. The sweep is open loop: the torque applied in a tick and the speed read in it are a pair.

`design::extract_modes<1>(table, {.min_coherence = 0.9f})` takes the highest local maximum of $`|G|`$ whose points are coherent, and its damping from the half-power width,

```math
\zeta \approx \frac{f_{hi} - f_{lo}}{2 f_n}
```

with $`f_{lo}`$ and $`f_{hi}`$ where $`|G| = |G|_{peak}/\sqrt 2`$, interpolated between the points.

---

## The axis (SIL)

The speed per torque through the motor's mechanical lag, then a structural mode:

```math
P(s) = \frac{K}{\tau_m s + 1}\cdot\frac{\omega_n^2}{s^2 + 2\zeta\omega_n s + \omega_n^2}, \qquad K = 2, \quad \tau_m = 5 \text{ ms}, \quad f_n = 120 \text{ Hz}, \quad \zeta = 0.03
```

discretized exactly at $`T_s`$ (the torque held over each period). The sweep measures the mode at 120.0 Hz with $`\zeta = 0.0304`$, and a coherence of 1 at the peak: the SIL has no noise.

---

## The notch

`design::notch({.center = f_n, .Q = 1/(8ζ)}, kTs)`: zeros on the unit circle at the mode, and a −3 dB width of $`f_n/Q = 8\zeta f_n`$, four times the resonance's half-power band $`2\zeta f_n`$. A notch as narrow as the resonance takes its center and leaves its shoulders; four times as wide takes those too, and tolerates the mode drifting with the load. `notch.set_gains(notch_for(table))` installs it in the sketch's `Biquad`, which has no design until then.

The SIL runs the same sweep again through the notch, as the sketch's commands go, and measures that path with the same estimator: 87 dB less at 120 Hz, and the highest $`|G|`$ left in the band is 1.9 at 111 Hz, where the resonance's was 8.5.
