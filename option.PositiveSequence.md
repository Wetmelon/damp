# PositiveSequence

Locks a PLL to the positive sequence of an unbalanced or distorted three-phase input.

Header <damp/filters/pll.hpp>, Kind design::kind::PLLInput, Category PLL inputs

## Description

The design deploys as `DSOGIPLL`, which separates the sequences with two quadrature generators ahead of the same loop filter. Its `step()` takes the input's $\alpha\beta$ components, `clarke_transform(v_abc)`. `sogi_gain` is the generators' damping gain: a lower one filters harmonics harder and settles later. Set `reject_dc = true` when the components carry a DC offset, a current sensor's for example. Each generator then takes the offset out of its quadrature.

```cpp
constexpr double kTs = 1e-4;
constexpr double kWn = 2.0 * damp::numbers::pi_v<double> * 10.0; // ωn [rad/s]
constexpr auto   kPll = design::pll({.frequency = 50.0, .natural_frequency = kWn}, kTs, design::PositiveSequence{.reject_dc = true});
```

## Fields

```cpp
design::PositiveSequence{.sogi_gain = …, .reject_dc = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.sogi_gain` | `T` | Damping gain of both quadrature generators, finite and > 0 (typically 1–2; default √2). |
| `.reject_dc` | `bool` | Whether both generators take a DC offset out of the quadrature, an MSTOGI each in place of a SOGI (default false). |

## Designs

- `design::pll`
