# design::margins_from_frf

Computes the gain and phase margins of a loop from its measured frequency response.

Header <damp/identification/frequency_response.hpp>, Category System identification

## Overview

Give it the open loop $L$, the controller times the plant. A table of the plant alone gives the margins of unity feedback around it. To measure $L$ on the running loop, add the excitation at the plant's input and push the controller's output negated, as `FrequencyResponseEstimator` says. For the margins of a model rather than a measurement, use `analysis::bode` or `analysis::disk_margin` on the host.

## Example

```cpp
// frf is a FrequencyResponseEstimator<41> whose table holds the open loop
const auto margins = design::margins_from_frf(frf.table());
// if (margins.has_phase_margin): margins.phase_margin, at margins.gain_crossover_frequency
```

## Description

- `design::margins_from_frf(table);`: Finds the gain crossover and the phase crossover of the table, and the margin at each.

```cpp
template<size_t NFreq, typename T = float>
constexpr FRFMargins<T> design::margins_from_frf(const damp::array<FRFPoint<T>, NFreq>& table);
```

Each margin is read at the first crossing in the table. The phases may be wrapped into one turn: successive points are unwrapped by the shortest arc. Space the points so that the true phase moves by less than 180° between two of them. A point that is not `valid` is skipped, and so is a crossing next to it.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `table` | `damp::array<FRFPoint<T>, NFreq>` | The measured points of the open loop, in ascending order of frequency, at least 2. |

## Output arguments

The margins found (`FRFMargins`). `success` is false when the table holds neither crossover.

| Member | Meaning |
| --- | --- |
| `phase_margin` | Phase margin at the gain crossover [deg], from −180 to 180; negative on an unstable closed loop. |
| `gain_crossover_frequency` | Frequency where \|L\| falls through 1 [Hz]. |
| `gain_margin_db` | Gain margin at the phase crossover [dB]; positive when \|L\| is below 1 there. |
| `phase_crossover_frequency` | Frequency where the phase crosses −180° [Hz]. |
| `has_phase_margin` | True when the table holds a gain crossover. |
| `has_gain_margin` | True when the table holds a phase crossover. |
| `success` | True when at least one margin was found. |

#### Functions

- `as<U>();`: Returns the same margins in another scalar.

```cpp
template<typename U>
constexpr FRFMargins<U> as() const;
```

## Algorithm

The gain crossover is where $|L|$ falls through 1, and the phase margin is $180^\circ + \angle L$ there. The phase crossover is where $\angle L$ crosses $-180^\circ$, and the gain margin is $-20\log_{10}|L|$ there. Both are interpolated linearly between two points.

## Compare with MATLAB®

Compare with MATLAB®'s margin on an frd model of the measured open loop.
