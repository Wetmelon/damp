# PRBSSpec

Sets a pseudo-random binary sequence's two levels, its length, the time each chip lasts, and its seed.

Header <damp/identification/excitation/prbs.hpp>, Category Test signals

## Description

The command is `+amplitude` or `-amplitude` for each chip, one `clock_period` long. An order `n` gives a sequence of $2^n - 1$ chips, so the test lasts $(2^n - 1)$ times `clock_period`.

## Fields

```cpp
design::PRBSSpec{.amplitude = …, .lfsr_order = …, .clock_period = …, .seed = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.amplitude` | `T` | Level A of the command, which is +A or −A [units of u], finite and > 0 (default 1). |
| `.lfsr_order` | `size_t` | Order n of the shift register, from 2 to 16 (default 10): 2ⁿ − 1 chips. |
| `.clock_period` | `T` | Time each chip lasts [s], finite and > 0 (default 1e-3). |
| `.seed` | `uint32_t` | Start state of the shift register, its `lfsr_order` low bits not all 0 (default 1): another seed starts the same sequence elsewhere. |

## Example call

```cpp
constexpr auto kRes = design::prbs(design::PRBSSpec{.amplitude = …, .lfsr_order = …, .clock_period = …, .seed = …}, kTs);
```

## Designs

- `design::prbs` its `spec` argument
