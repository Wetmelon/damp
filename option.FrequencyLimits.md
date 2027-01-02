# FrequencyLimits

Bounds the frequency tracked by a SOGI-FLL or PLL, in Hz.

Header <damp/filters/sogi.hpp>, Kind design::kind::FrequencyLimits, Category Limits

## Description

The tracked frequency is clamped into the limits each tick. They bound the frequency itself, not its offset from nominal: `FrequencyLimits{.lower = 45.0, .upper = 65.0}` suits a 50 Hz grid. If you leave out `.lower`, it is 0.5 Hz. If you leave out `.upper`, it is the highest frequency the loop's front end can run at, and a higher `.upper` is held to that too. The runtime's `frequency_limits()` and `set_limits()` read and move the limits.

Without this option, `design::pll` keeps the frequency within half the nominal one either side of it, 25 to 75 Hz about 50 Hz, and `design::sogi_fll` within the defaults above.

## Fields

```cpp
design::FrequencyLimits{.lower = …, .upper = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.lower` | `T` | Lower frequency bound [Hz], > 0 (default 0.5 Hz). |
| `.upper` | `T` | Upper frequency bound [Hz] (default, and at most, the highest frequency the loop's front end can run at). |

## Designs

- `design::pll`

The loop filter's output is clamped so that the frequency stays in them. Its integral holds against that clamp, back-calculated with the tracking time Tᵢ = Kp/Kᵢ. Without this option the limits are half the nominal frequency either side of it, 25 to 75 Hz about 50 Hz. The upper end is held to the highest frequency the input's front end runs at: 90 % of a quadrature generator's stability bound, or half the sample rate on a `ThreePhase` input.

- `design::sogi_fll`
