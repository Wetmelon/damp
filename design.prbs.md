# design::prbs

Designs a pseudo-random binary sequence (PRBS), which switches a command between two opposite levels in a fixed, repeatable pattern. Use it to excite a plant while you identify it, with a `FirstOrderPlantEstimator` for example. Deploy the result as `PRBS excitation{res.as<float>()}`, and call `step()` once per tick until `done()`.

Header <damp/estimation/excitation/prbs.hpp>, Category Test signals

## Description

- `design::prbs(config, Ts);`: Designs a PRBS from its level, its order, and its chip period, at the sample period Ts.

```cpp
template<typename T = double>
constexpr PRBSResult<T> design::prbs(const PRBSConfig<T>& config, T Ts);
```

The sequence is of maximal length: an order `n` gives $2^n - 1$ chips before it repeats. The level can change only every `clock_period_s`, one chip.

```cpp
constexpr double kTs = 1e-2;
constexpr auto kPrbs = design::prbs({.amplitude = 0.5, .lfsr_order = 7, .clock_period_s = 0.1}, kTs); // 127 chips, 12.7 s
static constinit PRBS excitation{kPrbs.as<float>()}; // PRBS<float>
// each tick, until excitation.done(): u = excitation.step();
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `config` | `PRBSConfig<T>` | Level, order, chip period, and seed. |
| `Ts` | `T` | Sample period of `step()` [s], finite, positive, and at most `clock_period_s`. |

## Output arguments

Design result (`PRBSResult`) holding the configuration, the length in chips, Ts, and the status.

| Member | Meaning |
| --- | --- |
| `config` | The configuration, as given. |
| `period_bits` | Length of the sequence in chips, 2ⁿ − 1; 0 for a failed design. |
| `success` | True when status == `DesignStatus::ok`. |
| `Ts` | Sample period of `step()` [s]. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

The result runs as `PRBS`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive, or is above `clock_period_s`, where `step()` would skip chips. |
| `invalid_parameter` | `amplitude` or `clock_period_s` is not finite and positive, `lfsr_order` is not from 2 to 16, or the `lfsr_order` low bits of `seed` are all 0. |

## Algorithm

The sequence comes from a Galois linear-feedback shift register of `n` bits with a maximal-length feedback mask, which passes through every state but 0 once per period. Its lowest bit selects the level, `+amplitude` for 1 and `-amplitude` for 0. One period therefore holds `+amplitude` for one chip more than `-amplitude`.
