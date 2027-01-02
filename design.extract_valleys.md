# design::extract_valleys

Extracts the anti-resonances of a measured frequency response, with the frequency, the damping ratio, and the gain of each, each a `ResonantMode` whose `.gain` is the valley's depth.

Header <damp/identification/frequency_response.hpp>, Category System identification

## Overview

Use them to place the zeros of a two-mass model, or a `design::peaking` filter, for example. The table is the one a `FrequencyResponseEstimator` measured, its frequencies in ascending order.

## Example

```cpp
// frf is a FrequencyResponseEstimator<41> whose table is measured
const auto valleys = design::extract_valleys<2>(frf.table(), {.max_valley_gain = 0.2f}); // at most 2 of 41 points
// if (valleys.success): valleys.modes[0].frequency, .damping_ratio and .gain are the deepest one's
```

## Description

- `design::extract_valleys<MaxModes>(table, spec);`: Finds at most MaxModes local minima of |G| in the table, the deepest first.

```cpp
template<size_t MaxModes, typename T = float, size_t NFreq>
constexpr ModeExtractorResult<MaxModes, T> design::extract_valleys(
    const damp::array<FRFPoint<T>, NFreq>& table,
    const ModeExtractorSpec<T>& spec = {});
```

An anti-resonance is a point whose |G| is below its left neighbor's and not above its right one's. Its frequency is the point's own, so space the table's points closely around it.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `MaxModes` | template argument, `size_t` | Most anti-resonances to keep: `extract_valleys<2>(table)`. |
| `table` | `damp::array<FRFPoint<T>, NFreq>` | The measured points, in ascending order of frequency, at least 3. |
| `spec` | `ModeExtractorSpec<T>` | Which valleys are kept; left out, every one whose bandwidth the table shows. |

## Output arguments

The anti-resonances (`ModeExtractorResult`), the lowest |G| first. `success` is false when there is none.

| Member | Meaning |
| --- | --- |
| `modes` | The modes found, the first count entries: peaks from the highest \|G\| down, valleys from the lowest up. |
| `count` | Number of modes found, at most MaxModes. |
| `success` | True when at least one mode was found. |

#### Functions

- `as<U>();`: Returns the same modes in another scalar.

```cpp
template<typename U>
constexpr ModeExtractorResult<MaxModes, U> as() const;
```

## Algorithm

The damping ratio comes from the double-power bandwidth, $\zeta \approx \Delta f / (2 f_n)$, with $\Delta f$ the width of the valley where $|G| = \sqrt{2}\,|G|_{min}$, interpolated linearly between the points.

## References

- "Vibration Testing: Theory and Practice" (McConnell, 1995)
