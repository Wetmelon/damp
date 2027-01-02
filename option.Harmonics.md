# Harmonics

Adds a parallel resonator at each listed harmonic of ω₀, such as `Harmonics{1, 5, 7}`.

Header <damp/controllers/pr.hpp>, Kind design::kind::Harmonics, Category Single-loop control

## Description

Each listed order $h$ gets one resonant term, of gain $K_i / h$ at $h\omega_0$. The proportional term is applied once. Without this option the controller has one resonance, at $\omega_0$.

List each order once, in increasing order, with the fundamental 1 first when it is among them. A clamp's excess is taken from the resonators in that order, and two resonators at one frequency would double its gain. The design refuses with `DesignStatus::invalid_parameter` an order of 0 (DC is not a resonant target), an order listed twice or below the one before it, and a resonance at or above Nyquist. The length is deduced from the list: `Harmonics{1, 5, 7}` or `Harmonics{{1, 5, 7}}`.

Use a bank to target a few specific harmonics with independent resonators. Use `design::repetitive` to reject every harmonic of a period with one delay loop.

## Fields

```cpp
design::Harmonics{…}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.orders` | `size_t[N]` | Strictly increasing harmonic orders h ≥ 1 (1 is the fundamental). |

## Designs

- `design::pr`

Gives one resonator per listed order (`PRResult::harmonics`), and the spec's gains are the fundamental's.
