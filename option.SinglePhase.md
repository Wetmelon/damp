# SinglePhase

Locks a PLL to a single-phase input, with a quadrature generator that builds its second axis.

Header <damp/filters/pll.hpp>, Kind design::kind::PLLInput, Category PLL inputs

## Description

The design deploys as `SinglePhasePLL`, whose `step()` takes one sample. Its quadrature generator, an `MSTOGI`, also rejects a DC offset. `sogi_gain` is the generator's damping gain: a lower one filters harmonics harder and settles later.

An `integrator_leak` above 0 bleeds the loop filter's integral toward 0, so that a transient or a biased phase error does not leave a lasting frequency offset. The leak costs lock accuracy: away from the nominal frequency it leaves a steady phase error.

```cpp
constexpr double kTs = 1e-4;
constexpr double kWn = 2.0 * damp::numbers::pi_v<double> * 10.0; // ωn [rad/s]
constexpr auto   kPll = design::pll({.frequency = 50.0, .natural_frequency = kWn}, kTs, design::SinglePhase{.integrator_leak = 0.5, .sogi_gain = 1.0});
```

## Fields

```cpp
design::SinglePhase{.integrator_leak = …, .sogi_gain = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.integrator_leak` | `T` | Rate the loop filter's integral bleeds at, 1 over its time constant [1/s], in [0, 1/Ts]; 0 (default) is a pure integrator. |
| `.sogi_gain` | `T` | Quadrature-generator damping gain, finite and > 0 (typically 1–2; default √2). |

## Designs

- `design::pll`
