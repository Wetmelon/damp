# design::prbs

Designs a pseudo-random binary sequence (PRBS), which switches a command between two opposite levels in a fixed, repeatable pattern.

Header <damp/identification/excitation/prbs.hpp>, Category Test signals

## Overview

Use it to excite a plant while you identify it, with a `FirstOrderPlantEstimator` for example. To measure a frequency response, excite the plant with a `design::stepped_sine` or a `design::multi_sine` instead, whose spec designs a `FrequencyResponseEstimator`. Deploy the result as `PRBS excitation{res.as<float>()}`, and call `step()` once per tick until `done()`.

## Example

```cpp
constexpr double kTs = 1e-2;
constexpr auto kPrbs = design::prbs({.amplitude = 0.5, .lfsr_order = 7, .clock_period = 0.1}, kTs); // 127 chips, 12.7 s
static constinit PRBS excitation{kPrbs.as<float>()}; // PRBS<float>
// each tick, until excitation.done(): u = u_op + excitation.step();
```

## Description

- `design::prbs(spec, Ts);`: Designs a PRBS from its level, its order, and its chip period, at the sample period Ts.

```cpp
template<typename T = double>
constexpr PRBSResult<T> design::prbs(const PRBSSpec<T>& spec, T Ts);
```

The sequence is of maximal length: an order `n` gives $2^n - 1$ chips before it repeats. The level can change only every `clock_period`, one chip. The sequence is about 0: add it to the command that holds the plant at its operating point, `u = u_op + excitation.step()`.

Choose the chip from the plant's time constant τ. The sequence's power falls by 3 dB at about 0.44/`clock_period` Hz, so a chip from τ/2 to τ excites the band the plant responds in, where a much shorter one spends its power above it. The longest run of one level is `n` chips: make it longer than the plant's rise time, so that the record holds its gain too. A higher order averages more noise over a longer test. `examples/estimation/fo_plant_inertia/` excites an axis with τ = 0.2 s through chips of 0.1 s at order 7.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `PRBSSpec<T>` | Level, order, chip period, and seed. |
| `Ts` | `T` | Sample period of `step()` [s], finite, positive, and at most `clock_period`. |

## Output arguments

Design result (`PRBSResult`) holding the spec, the length in chips, Ts, and the status.

| Member | Meaning |
| --- | --- |
| `spec` | The spec it runs. |
| `period_bits` | Length of the sequence in chips, 2ⁿ − 1; 0 for a failed design. |
| `success` | True when status == `DesignStatus::ok`. |
| `Ts` | Sample period of `step()` [s]. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

#### Functions

- `as<U>();`: Returns the same design in another scalar.

```cpp
template<typename U>
constexpr PRBSResult<U> as() const;
```

The result runs as `PRBS`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive, or is above `clock_period`, where `step()` would skip chips. |
| `invalid_parameter` | `amplitude` or `clock_period` is not finite and positive, `lfsr_order` is not from 2 to 16, or the `lfsr_order` low bits of `seed` are all 0. |

## Algorithm

The sequence comes from a Galois linear-feedback shift register of `n` bits with a maximal-length feedback mask, which passes through every state but 0 once per period. Its lowest bit selects the level, `+amplitude` for 1 and `-amplitude` for 0. One period therefore holds `+amplitude` for one chip more than `-amplitude`.

## Compare with MATLAB®

Compare with MATLAB®'s idinput with the type 'prbs', a maximal-length sequence of two levels.

## Examples

fo_plant_inertia

Online J and b — the nameplate, the estimator and the excitation the firmware deploys (single source of truth)
